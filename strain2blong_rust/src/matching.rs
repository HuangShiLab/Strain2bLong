//! Banded Levenshtein edit distance.

/// Banded Levenshtein distance. Returns max_d+1 if distance exceeds max_d.
pub fn edit_distance_banded(a: &[u8], b: &[u8], max_d: usize) -> usize {
    let la = a.len();
    let lb = b.len();
    if la.abs_diff(lb) > max_d {
        return max_d + 1;
    }
    let inf = max_d + 1;
    let mut prev: Vec<usize> = (0..=lb).collect();
    for i in 1..=la {
        let lo = (i.saturating_sub(max_d)).max(1);
        let hi = (i + max_d).min(lb);
        let mut cur = vec![inf; lb + 1];
        if lo == 1 {
            cur[0] = i;
        }
        let ai = a[i - 1];
        for j in lo..=hi {
            let cost = if ai == b[j - 1] { 0 } else { 1 };
            let mut v = prev[j] + 1;
            if cur[j - 1] + 1 < v {
                v = cur[j - 1] + 1;
            }
            if prev[j - 1] + cost < v {
                v = prev[j - 1] + cost;
            }
            cur[j] = v;
        }
        if cur[lo..=hi].iter().min().unwrap_or(&inf) > &max_d {
            return inf;
        }
        prev = cur;
    }
    prev[lb]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_basic() {
        assert_eq!(edit_distance_banded(b"AAAA", b"AAAA", 3), 0);
        assert_eq!(edit_distance_banded(b"AAAA", b"AATA", 3), 1);
        assert_eq!(edit_distance_banded(b"AAAA", b"AAA", 3), 1);
        assert_eq!(edit_distance_banded(b"AAAA", b"TTTT", 3), 4);
    }

    #[test]
    fn test_band_limit() {
        assert_eq!(edit_distance_banded(&vec![b'A'; 32], &vec![b'T'; 32], 6), 7);
    }
}
