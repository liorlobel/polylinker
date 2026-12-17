//! Which codons a coding sequence actually used.
//!
//! # What this reports, and what it refuses to
//!
//! **Usage, not adaptation.** Counts, frequency per thousand, and RSCU -- all
//! three are properties of the sequence in front of you and of the genetic code
//! you read it with. Nothing here compares your gene to a host.
//!
//! The number people usually want next is CAI, and CAI is not here, for a
//! reason worth stating plainly: CAI is defined against a **reference set of
//! highly expressed genes from a particular organism**, and the answer changes
//! with the reference. Shipping one would mean either redistributing a codon
//! usage database -- the same licensing question this tree already answers "no"
//! to for REBASE -- or inventing a reference and not saying so. A CAI printed
//! without naming its reference set is a number that cannot be reproduced, and
//! two tools disagreeing on it is the normal case rather than a bug.
//!
//! What *is* here is the half that needs no reference: how this sequence spends
//! its synonymous choices. [`crate::compose::gc3`] is the other half.
//!
//! # Why the code is a parameter
//!
//! Which codons are synonymous is a property of the genetic code, and this tree
//! offers 27 of them with a per-feature override. Under table 1 `TGA` is a stop
//! and tryptophan has one codon; under table 4 `TGA` is tryptophan and it has
//! two. A module that assumed the standard table would compute the wrong
//! families on any mitochondrial or mycoplasmal CDS in this corpus, and the
//! numbers would look entirely plausible.
//!
//! The families are therefore read out of [`pl_core::translate::Code`] at call
//! time rather than tabulated here.

use pl_core::translate::Code;

/// Codons in NCBI's order: base 1 slowest, `TCAG` on each position.
///
/// `pl_core::translate::Code::amino_acids` is in this order, which is what lets
/// a family be derived from it rather than listed.
#[inline]
fn base_index(b: u8) -> Option<usize> {
    match b.to_ascii_uppercase() {
        b'T' | b'U' => Some(0),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    }
}

/// The NCBI index of a codon, or `None` if any base is not `A`, `C`, `G`, `T`
/// or `U`.
pub fn codon_index(codon: &[u8]) -> Option<usize> {
    if codon.len() < 3 {
        return None;
    }
    Some(base_index(codon[0])? * 16 + base_index(codon[1])? * 4 + base_index(codon[2])?)
}

/// The codon at an NCBI index, as three bases.
pub fn codon_at(i: usize) -> [u8; 3] {
    const B: [u8; 4] = *b"TCAG";
    [B[(i / 16) % 4], B[(i / 4) % 4], B[i % 4]]
}

/// One row of the usage table.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Row {
    pub codon: [u8; 3],
    /// The residue this codon encodes under the code that was used, or `*`.
    pub residue: u8,
    pub count: u64,
    /// Occurrences per thousand codons counted.
    pub per_thousand: f64,
    /// Relative synonymous codon usage: this codon's count over the mean count
    /// in its synonymous family.
    ///
    /// `1.0` is even usage within the family. `None` when the family was never
    /// used at all -- an unused family has no *relative* usage, and `0.0` would
    /// claim the codon was avoided rather than that the residue never occurred.
    pub rscu: Option<f64>,
    /// How many codons encode this residue under this code.
    pub family: usize,
}

/// What a coding sequence spent its codons on.
#[derive(Debug, Clone)]
pub struct CodonUsage {
    /// The table the families were derived from.
    pub table: u8,
    /// Whole codons whose three bases were all unambiguous.
    pub counted: u64,
    /// Whole codons holding a base that is not `A`, `C`, `G`, `T` or `U`, and
    /// so cannot be assigned to a family.
    pub untranslatable: u64,
    /// Bases at the end that do not make up a whole codon.
    ///
    /// Non-zero means the sequence is not a multiple of three, which usually
    /// means the annotation is off rather than that the last codon is partial.
    pub trailing_bases: u64,
    counts: [u64; 64],
}

impl CodonUsage {
    /// Count the codons of `cds`, read in frame from its first base.
    ///
    /// Whitespace and digits are skipped, so a GenBank `ORIGIN` block or a
    /// wrapped FASTA record can be handed in whole.
    pub fn of(cds: &[u8], code: Code) -> Self {
        let bases: Vec<u8> = cds
            .iter()
            .copied()
            .filter(|b| b.is_ascii_alphabetic())
            .collect();
        let whole = bases.len() / 3;
        let mut counts = [0u64; 64];
        let mut untranslatable = 0u64;
        for c in 0..whole {
            match codon_index(&bases[c * 3..c * 3 + 3]) {
                Some(i) => counts[i] += 1,
                None => untranslatable += 1,
            }
        }
        Self {
            table: code.id,
            counted: counts.iter().sum(),
            untranslatable,
            trailing_bases: (bases.len() % 3) as u64,
            counts,
        }
    }

    /// Count several coding sequences, each in its own frame, and sum them.
    ///
    /// # Why this is not `of(&parts.concat(), code)`
    ///
    /// Because concatenation moves the frame. A CDS whose length is not a
    /// multiple of three -- which is common, since an annotation may or may not
    /// include the stop codon, and some are simply off by one -- leaves a
    /// trailing base that shifts every CDS after it in the joined sequence. The
    /// codons counted for those are then real triplets read in the wrong frame,
    /// which is the failure mode that produces a plausible table of nonsense.
    ///
    /// Counting each part separately also makes `trailing_bases` mean what it
    /// says: the number of bases left over across all of them, which is a count
    /// of suspect annotations rather than an artefact of the join order.
    pub fn of_parts<T: AsRef<[u8]>>(parts: &[T], code: Code) -> Self {
        let mut total = Self {
            table: code.id,
            counted: 0,
            untranslatable: 0,
            trailing_bases: 0,
            counts: [0u64; 64],
        };
        for part in parts {
            let u = Self::of(part.as_ref(), code);
            total.counted += u.counted;
            total.untranslatable += u.untranslatable;
            total.trailing_bases += u.trailing_bases;
            for (a, b) in total.counts.iter_mut().zip(u.counts.iter()) {
                *a += *b;
            }
        }
        total
    }

    /// Count for one NCBI codon index.
    pub fn count(&self, i: usize) -> u64 {
        self.counts.get(i).copied().unwrap_or(0)
    }

    /// Every codon, in NCBI order, with its family statistics.
    ///
    /// `code` must be the one [`CodonUsage::of`] was given; it is taken again
    /// rather than stored because a `Code` is a lookup table and the struct is
    /// cheap to pass around without one.
    pub fn rows(&self, code: Code) -> Vec<Row> {
        let aas = code.amino_acids().as_bytes();
        // Family totals and sizes, per residue letter.
        let mut family_total = [0u64; 128];
        let mut family_size = [0usize; 128];
        for (i, &aa) in aas.iter().enumerate() {
            family_total[aa as usize] += self.counts[i];
            family_size[aa as usize] += 1;
        }
        (0..64)
            .map(|i| {
                let aa = aas[i];
                let total = family_total[aa as usize];
                let size = family_size[aa as usize];
                let rscu = (total > 0).then(|| self.counts[i] as f64 * size as f64 / total as f64);
                Row {
                    codon: codon_at(i),
                    residue: aa,
                    count: self.counts[i],
                    per_thousand: if self.counted > 0 {
                        1000.0 * self.counts[i] as f64 / self.counted as f64
                    } else {
                        0.0
                    },
                    rscu,
                    family: size,
                }
            })
            .collect()
    }

    /// The codons whose RSCU is furthest below even usage, worst first.
    ///
    /// These are the synonymous choices this sequence avoided. Whether that
    /// matters depends on the host, which this crate deliberately knows nothing
    /// about -- see the module header. `min_family` skips residues with only
    /// one codon, where there was no choice to make and RSCU is always 1.
    pub fn least_used(&self, code: Code, min_family: usize) -> Vec<Row> {
        let mut v: Vec<Row> = self
            .rows(code)
            .into_iter()
            .filter(|r| r.family >= min_family && r.rscu.is_some() && r.residue != b'*')
            .collect();
        v.sort_by(|a, b| {
            a.rscu
                .unwrap()
                .partial_cmp(&b.rscu.unwrap())
                .unwrap_or(std::cmp::Ordering::Equal)
                .then(a.codon.cmp(&b.codon))
        });
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn standard() -> Code {
        pl_core::translate::table(1).expect("table 1 exists")
    }

    /// The index mapping is the load-bearing assumption: every family below is
    /// derived from `amino_acids()` being in this exact order.
    #[test]
    fn codon_order_is_ncbis() {
        assert_eq!(codon_index(b"TTT"), Some(0));
        assert_eq!(codon_index(b"TTC"), Some(1));
        assert_eq!(codon_index(b"GGG"), Some(63));
        assert_eq!(codon_at(0), *b"TTT");
        assert_eq!(codon_at(63), *b"GGG");
        // And it round-trips for all 64.
        for i in 0..64 {
            assert_eq!(codon_index(&codon_at(i)), Some(i), "index {i}");
        }
    }

    /// `amino_acids()` must agree with the order above, or every family is
    /// wrong. Checked against codons whose residue nobody disputes.
    #[test]
    fn the_code_reads_in_the_same_order() {
        let aas = standard().amino_acids().as_bytes();
        assert_eq!(aas.len(), 64);
        assert_eq!(aas[codon_index(b"ATG").unwrap()], b'M', "ATG is methionine");
        assert_eq!(aas[codon_index(b"TGG").unwrap()], b'W', "TGG is tryptophan");
        assert_eq!(aas[codon_index(b"TAA").unwrap()], b'*', "TAA is a stop");
        assert_eq!(aas[codon_index(b"GGC").unwrap()], b'G', "GGC is glycine");
    }

    #[test]
    fn rna_counts_as_the_same_codon() {
        assert_eq!(codon_index(b"UUU"), codon_index(b"TTT"));
    }

    #[test]
    fn counts_whole_codons_and_names_the_remainder() {
        let u = CodonUsage::of(b"ATGATGAT", standard());
        assert_eq!(u.counted, 2);
        assert_eq!(u.trailing_bases, 2, "8 bases is two codons and two over");
    }

    #[test]
    fn an_ambiguous_codon_is_counted_separately_not_dropped() {
        let u = CodonUsage::of(b"ATGNNNATG", standard());
        assert_eq!(u.counted, 2);
        assert_eq!(u.untranslatable, 1);
    }

    #[test]
    fn whitespace_and_numbers_are_skipped() {
        let a = CodonUsage::of(b"   1 atgatg\n", standard());
        let b = CodonUsage::of(b"ATGATG", standard());
        assert_eq!(a.counted, b.counted);
        assert_eq!(a.count(codon_index(b"ATG").unwrap()), 2);
    }

    /// Even usage within a family is 1.0, by construction.
    #[test]
    fn even_usage_is_one() {
        // The four glycine codons, once each.
        let u = CodonUsage::of(b"GGTGGCGGAGGG", standard());
        for r in u.rows(standard()) {
            if r.residue == b'G' {
                assert_eq!(r.rscu, Some(1.0), "{:?}", String::from_utf8_lossy(&r.codon));
            }
        }
    }

    /// A residue with one codon has no synonymous choice, so its RSCU is
    /// always 1 and says nothing.
    #[test]
    fn a_single_codon_family_is_always_one() {
        let u = CodonUsage::of(b"ATGTGG", standard());
        let rows = u.rows(standard());
        let met = rows[codon_index(b"ATG").unwrap()];
        assert_eq!((met.family, met.rscu), (1, Some(1.0)));
        // And `least_used` excludes it, because there was nothing to choose.
        assert!(u
            .least_used(standard(), 2)
            .iter()
            .all(|r| r.codon != *b"ATG"));
    }

    /// Exclusive use of one codon in a four-fold family is RSCU 4.
    #[test]
    fn exclusive_use_saturates_at_the_family_size() {
        let u = CodonUsage::of(b"GGTGGTGGTGGT", standard());
        let rows = u.rows(standard());
        assert_eq!(rows[codon_index(b"GGT").unwrap()].rscu, Some(4.0));
        assert_eq!(rows[codon_index(b"GGC").unwrap()].rscu, Some(0.0));
    }

    /// An unused family has no relative usage, and must not read as "avoided".
    #[test]
    fn an_unused_family_is_none_not_zero() {
        let u = CodonUsage::of(b"GGTGGT", standard());
        let rows = u.rows(standard());
        // No tryptophan anywhere, so its family total is zero.
        assert_eq!(rows[codon_index(b"TGG").unwrap()].rscu, None);
        // Glycine was used, so its unused members are a real zero.
        assert_eq!(rows[codon_index(b"GGC").unwrap()].rscu, Some(0.0));
    }

    /// The reason `code` is a parameter: `TGA` changes meaning between tables,
    /// and with it the size of tryptophan's family.
    #[test]
    fn the_table_decides_the_families() {
        let t1 = standard();
        let t4 = pl_core::translate::table(4).expect("table 4 exists");
        let seq = b"TGGTGA";

        let r1 = CodonUsage::of(seq, t1).rows(t1);
        assert_eq!(r1[codon_index(b"TGA").unwrap()].residue, b'*');
        assert_eq!(
            r1[codon_index(b"TGG").unwrap()].family,
            1,
            "W has one codon"
        );

        let r4 = CodonUsage::of(seq, t4).rows(t4);
        assert_eq!(
            r4[codon_index(b"TGA").unwrap()].residue,
            b'W',
            "table 4 reads TGA as tryptophan"
        );
        assert_eq!(r4[codon_index(b"TGG").unwrap()].family, 2, "W has two");
        // And the same sequence is even usage under 4 and not under 1.
        assert_eq!(r4[codon_index(b"TGG").unwrap()].rscu, Some(1.0));
    }

    /// The reason `of_parts` exists: joining shifts the frame.
    #[test]
    fn counting_parts_separately_is_not_counting_them_joined() {
        // Four bases, so the second part starts one base out in a join.
        let parts: Vec<&[u8]> = vec![b"ATGA", b"GGTGGTGGT"];
        let apart = CodonUsage::of_parts(&parts, standard());
        let joined = CodonUsage::of(b"ATGAGGTGGTGGT", standard());

        // Counted separately, the second part is three clean glycines.
        assert_eq!(apart.count(codon_index(b"GGT").unwrap()), 3);
        // Joined, the leftover `A` shifts it and the glycines vanish into
        // AGG/TGG/TGG - real codons, wrong frame, plausible table.
        assert_eq!(joined.count(codon_index(b"GGT").unwrap()), 0);
        assert_ne!(apart.counts, joined.counts);

        // And the leftover is reported rather than absorbed by the join.
        assert_eq!(apart.trailing_bases, 1);
        assert_eq!(joined.trailing_bases, 1, "13 bases is four codons and one");
    }

    #[test]
    fn of_parts_over_nothing_counts_nothing() {
        let empty: Vec<&[u8]> = vec![];
        assert_eq!(CodonUsage::of_parts(&empty, standard()).counted, 0);
    }

    #[test]
    fn per_thousand_sums_to_a_thousand() {
        let u = CodonUsage::of(b"ATGGGTGGCTAA", standard());
        let total: f64 = u.rows(standard()).iter().map(|r| r.per_thousand).sum();
        assert!((total - 1000.0).abs() < 1e-9, "summed to {total}");
    }

    #[test]
    fn an_empty_sequence_counts_nothing_and_divides_by_nothing() {
        let u = CodonUsage::of(b"", standard());
        assert_eq!(u.counted, 0);
        assert!(u.rows(standard()).iter().all(|r| r.per_thousand == 0.0));
        assert!(u.rows(standard()).iter().all(|r| r.rscu.is_none()));
    }
}
