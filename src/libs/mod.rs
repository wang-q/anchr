pub mod asm;
pub mod ena;
pub mod fmt;
pub mod fq;
pub mod map;
pub mod olc;
pub mod qc;

/// First index whose packed key is `>= key` (keys sorted, `key_bytes` each).
pub(crate) fn lower_bound(
    keys: &[u8],
    key_bytes: usize,
    key: &pgr::libs::kmer::key::Kmer,
) -> usize {
    let mut lo = 0usize;
    let mut hi = keys.len() / key_bytes;
    while lo < hi {
        let mid = (lo + hi) / 2;
        if &keys[mid * key_bytes..(mid + 1) * key_bytes] < key.to_bytes() {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    lo
}

/// First index whose packed key is `> key` (keys sorted, `key_bytes` each).
pub(crate) fn upper_bound(
    keys: &[u8],
    key_bytes: usize,
    key: &pgr::libs::kmer::key::Kmer,
) -> usize {
    let mut lo = 0usize;
    let mut hi = keys.len() / key_bytes;
    while lo < hi {
        let mid = (lo + hi) / 2;
        if &keys[mid * key_bytes..(mid + 1) * key_bytes] <= key.to_bytes() {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    lo
}
