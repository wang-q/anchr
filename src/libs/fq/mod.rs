//! FASTQ read-processing algorithms.
//!
//! Business logic migrated from pgr; Phred quality handling stays in pgr
//! (`pgr::libs::fq::qual`, `pgr::libs::fq::pairs`). The general-purpose
//! FASTA/FASTQ reader also stays in pgr (`pgr::libs::fmt::seq`); `scan`
//! here is the zero-copy FASTQ scanner used by the QC hot path.

pub mod clump;
pub mod merge;
pub mod norm;
pub mod overlap;
pub mod sample;
pub mod scan;
pub mod split;
pub mod trim;
pub mod trim_adapter;

/// N bases get quality 0 and ACGT bases are raised to a minimum of 2
/// (bbduk `changequality`); shorter `qual` is left untouched.
pub(crate) fn change_quality(seq: &[u8], qual: &mut [u8]) {
    for (i, &b) in seq.iter().enumerate() {
        if i >= qual.len() {
            break;
        }
        let q = &mut qual[i];
        if b == b'N' || b == b'n' {
            *q = 0;
        } else if matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't') && *q < 2 {
            *q = 2;
        }
    }
}

/// `align2.QualityTools.PROB_ERROR` (f32, 128 entries).
pub(crate) fn prob_error() -> [f32; 128] {
    let mut r = [0f32; 128];
    for (i, v) in r.iter_mut().enumerate() {
        *v = (10f64.powf(-0.1 * i as f64)) as f32;
    }
    r[0] = 0.75;
    r[1] = 0.7;
    r
}

/// Best overlap ratio of `a` vs `b` over all insert offsets (BBMerge
/// `findBestRatio` semantics, shared by overlap/merge and trim-adapter).
#[allow(clippy::too_many_arguments)]
pub(crate) fn find_best_ratio(
    a: &[u8],
    b: &[u8],
    min_overlap0: usize,
    min_overlap: usize,
    min_insert: usize,
    max_ratio: f32,
    offset: f32,
    g_incr: f32,
    b_incr: f32,
) -> f32 {
    let alen = a.len() as i32;
    let blen = b.len() as i32;
    let n = b'N';
    let mut best_ratio = max_ratio + 0.0001;
    let halfmax = max_ratio * 0.5;
    let largest = alen + blen - min_overlap as i32;
    let smallest = min_insert as i32;
    let mut insert = largest;
    while insert >= smallest {
        let istart = if insert <= blen { 0 } else { insert - blen };
        let jstart = if insert >= blen { 0 } else { blen - insert };
        let overlap_length = (alen - istart).min(blen - jstart).min(insert);
        let badlimit = best_ratio * overlap_length as f32 + 20.0;
        let mut good = 0f32;
        let mut bad = 0f32;
        let imax = istart + overlap_length;
        let mut i = istart;
        let mut j = jstart;
        while i < imax && bad <= badlimit {
            let ca = a[i as usize];
            let cb = b[j as usize];
            if ca == cb {
                if ca != n {
                    good += g_incr;
                }
            } else {
                bad += b_incr;
            }
            i += 1;
            j += 1;
        }
        if bad <= badlimit {
            if bad == 0.0 && good > min_overlap0 as f32 && good < min_overlap as f32 {
                return 100.0;
            }
            let ratio = (bad + offset) / overlap_length as f32;
            if ratio < best_ratio {
                best_ratio = ratio;
                if good >= min_overlap as f32 && ratio < halfmax {
                    return best_ratio;
                }
            }
        }
        insert -= 1;
    }
    best_ratio
}
