#![forbid(unsafe_code)]

//! Deterministic order-preserving parallel chunk execution (`t=1 == t=N`).

use std::sync::atomic::{AtomicUsize, Ordering};
use std::thread;

/// Map `f` over `items` across `threads` OS threads using atomic work-stealing while strictly
/// preserving input element order in the returned `Vec<R>`, guaranteeing bitwise-identical
/// output regardless of thread count (`t=1` vs `t=N`).
pub fn par_map_ordered<T, R, F>(items: &[T], threads: usize, f: F) -> Vec<R>
where
    T: Sync,
    R: Send,
    F: Fn(&T) -> R + Sync,
{
    let n = items.len();
    if n == 0 {
        return Vec::new();
    }
    let n_threads = threads.max(1).min(n);
    if n_threads <= 1 {
        return items.iter().map(&f).collect();
    }

    let batch = if n <= n_threads * 32 {
        1
    } else {
        (n / (n_threads * 16)).clamp(1, 256)
    };
    let next = AtomicUsize::new(0);
    let f_ref = &f;
    let next_ref = &next;

    let mut per_worker: Vec<Vec<(usize, R)>> = Vec::with_capacity(n_threads);
    thread::scope(|scope| {
        let mut handles = Vec::with_capacity(n_threads);
        for _ in 0..n_threads {
            handles.push(scope.spawn(move || {
                let mut local: Vec<(usize, R)> = Vec::new();
                loop {
                    let start = next_ref.fetch_add(batch, Ordering::Relaxed);
                    if start >= n {
                        break;
                    }
                    let end = (start + batch).min(n);
                    local.reserve(end - start);
                    for (idx, item) in items.iter().enumerate().take(end).skip(start) {
                        local.push((idx, f_ref(item)));
                    }
                }
                local
            }));
        }
        for h in handles {
            per_worker.push(h.join().expect("osh_vcfeval::parallel worker panicked"));
        }
    });

    let mut slots: Vec<Option<R>> = (0..n).map(|_| None).collect();
    for worker_res in per_worker {
        for (idx, val) in worker_res {
            slots[idx] = Some(val);
        }
    }
    slots
        .into_iter()
        .map(|s| s.expect("missing par_map_ordered slot"))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn par_map_ordered_is_identical_across_thread_counts() {
        let data: Vec<u64> = (0..1000).collect();
        let r1 = par_map_ordered(&data, 1, |&x| x * x + 3 * x + 1);
        let r8 = par_map_ordered(&data, 8, |&x| x * x + 3 * x + 1);
        assert_eq!(r1, r8);
    }
}
