//! The thread pool the MM-PBSA calculations run in.
//!
//! rayon's global pool is created once when the program starts and cannot be
//! resized afterwards, so a kernel number set in the MM-PBSA Files menu
//! (option `-4`) after that would never reach a calculation started later in
//! the same session.  The calculations therefore run in a pool of their own:
//! [`install`] runs a calculation on that pool, which is rebuilt whenever the
//! kernel number changed since the previous calculation.  Every parallel
//! iterator the calculation reaches — the MM pairwise sums, the SA terms and
//! the parallel kernels of the PB solver — joins the pool too.

use std::sync::RwLock;

use rayon::{ThreadPool, ThreadPoolBuilder};

/// The pool of the last calculation and the kernel number it was built with.
static CALC_POOL: RwLock<Option<(usize, ThreadPool)>> = RwLock::new(None);

/// Runs `op` on the calculation pool of `n_kernels` threads.  The pool is
/// reused while the kernel number stays the same and rebuilt when it changed.
pub fn install<R: Send>(n_kernels: usize, op: impl FnOnce() -> R + Send) -> R {
    {
        let pool = CALC_POOL.read().unwrap_or_else(|e| e.into_inner());
        if let Some((n, pool)) = pool.as_ref() {
            if *n == n_kernels {
                return pool.install(op);
            }
        }
    }
    let mut slot = CALC_POOL.write().unwrap_or_else(|e| e.into_inner());
    match ThreadPoolBuilder::new().num_threads(n_kernels).build() {
        Ok(pool) => {
            *slot = Some((n_kernels, pool));
            slot.as_ref().unwrap().1.install(op)
        }
        Err(_) => op(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashSet;
    use rayon::prelude::*;

    /// The kernel number of option `-4` must reach the calculation that
    /// follows, also when it changed after the program started.
    #[test]
    fn calculations_run_with_the_requested_kernel_number() {
        assert_eq!(install(1, rayon::current_num_threads), 1);
        assert_eq!(install(3, rayon::current_num_threads), 3);

        // The worker threads of the nested parallel iterators belong to the
        // same pool.
        let counts: HashSet<usize> = install(2, || {
            (0..1000).into_par_iter().map(|_| rayon::current_num_threads()).collect()
        });
        assert_eq!(counts, [2].into_iter().collect());

        // Back to an earlier size: rebuilt again.
        assert_eq!(install(1, rayon::current_num_threads), 1);
    }
}
