//! Semantics of the parallel facade: order, first success, cancellation, panics, inline
//! execution and thread-count control. The parallel paths run with the `parallel` feature
//! (`cargo test --features parallel,test-hooks`); without it the same assertions check the
//! sequential loops.

use super::test_hooks::{with_stress_schedule, with_thread_count};
use super::*;
use std::collections::HashSet;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::Mutex;
use std::thread::ThreadId;
use std::time::{Duration, Instant};

const THREAD_COUNTS: [usize; 4] = [1, 2, 3, 8];

/// Run `operation` under every thread count, with and without a stress schedule.
fn for_each_schedule(mut operation: impl FnMut(&str)) {
    for threads in THREAD_COUNTS {
        with_thread_count(threads, || operation(&format!("{threads} threads")));
        for seed in [1, 0x5eed] {
            with_thread_count(threads, || {
                with_stress_schedule(seed, || {
                    operation(&format!("{threads} threads, stress seed {seed}"))
                })
            });
        }
    }
}

fn panic_message(payload: Box<dyn std::any::Any + Send>) -> String {
    payload
        .downcast_ref::<String>()
        .cloned()
        .or_else(|| payload.downcast_ref::<&str>().map(|text| text.to_string()))
        .unwrap_or_default()
}

/// The threads that ran the items of one region.
fn threads_of_region(estimate: WorkEstimate) -> HashSet<ThreadId> {
    let threads = Mutex::new(HashSet::new());
    ordered_map(&[0u8; 32], estimate, |_| {
        std::thread::sleep(Duration::from_micros(200));
        threads.lock().unwrap().insert(std::thread::current().id());
    });
    threads.into_inner().unwrap()
}

#[test]
fn ordered_map_preserves_input_order() {
    let items: Vec<u64> = (0..200).collect();
    let expected: Vec<u64> = items.iter().map(|x| x * x + 1).collect();
    for_each_schedule(|label| {
        let result = ordered_map(&items, WorkEstimate::heavy(), |x| x * x + 1);
        assert_eq!(result, expected, "{label}");
    });
    assert!(ordered_map(&[] as &[u64], WorkEstimate::heavy(), |x| *x).is_empty());
    assert_eq!(ordered_map(&[7u64], WorkEstimate::heavy(), |x| x + 1), [8]);
}

#[test]
fn ordered_map_with_state_matches_the_sequential_loop() {
    let items: Vec<u64> = (0..200).collect();
    let expected: Vec<u64> = items.iter().map(|x| x * 3 + 1).collect();
    for_each_schedule(|label| {
        // The scratch buffer is reused across items of a chunk; results must not see it.
        let result = ordered_map_with_state(
            &items,
            WorkEstimate::heavy(),
            || Vec::with_capacity(4),
            |scratch: &mut Vec<u64>, x| {
                scratch.clear();
                scratch.extend([*x, *x, *x]);
                scratch.iter().sum::<u64>() + 1
            },
        );
        assert_eq!(result, expected, "{label}");
    });
    let empty: Vec<u64> =
        ordered_map_with_state(&[] as &[u64], WorkEstimate::heavy(), || (), |_, x| *x);
    assert!(empty.is_empty());
}

#[test]
fn ordered_map_preserves_order_when_later_items_finish_first() {
    let items: Vec<u64> = (0..24).collect();
    for threads in [2, 8] {
        let result = with_thread_count(threads, || {
            ordered_map(&items, WorkEstimate::heavy(), |&x| {
                std::thread::sleep(Duration::from_micros((24 - x) * 300));
                x
            })
        });
        assert_eq!(result, items, "{threads} threads");
    }
}

#[test]
fn regions_use_the_pool_only_when_enabled_and_worthwhile() {
    let caller = std::thread::current().id();
    let only_caller = HashSet::from([caller]);
    // One thread, small regions, `sequential` and the arithmetic hooks run inline.
    with_thread_count(1, || {
        assert_eq!(threads_of_region(WorkEstimate::heavy()), only_caller);
    });
    with_thread_count(4, || {
        assert_eq!(
            threads_of_region(WorkEstimate::per_item_microseconds(1)),
            only_caller
        );
        assert_eq!(
            sequential(|| threads_of_region(WorkEstimate::heavy())),
            only_caller
        );
        let guard = crate::integer_elimination::ForcedFallback::engage();
        assert_eq!(threads_of_region(WorkEstimate::heavy()), only_caller);
        drop(guard);
        let parallel = threads_of_region(WorkEstimate::heavy());
        if parallel_execution_available() {
            assert!(!parallel.contains(&caller), "{parallel:?}");
            assert!(parallel.len() > 1, "{parallel:?}");
        } else {
            assert_eq!(parallel, only_caller);
        }
    });
    // The work threshold: 2 x 100 us reaches it, 2 x 99 us does not.
    assert!(WorkEstimate::per_item_microseconds(100).justifies_parallel_region(2));
    assert!(!WorkEstimate::per_item_microseconds(99).justifies_parallel_region(2));
    assert!(!WorkEstimate::heavy().justifies_parallel_region(1));
}

#[test]
fn region_thread_count_follows_the_inline_rules() {
    with_thread_count(1, || assert_eq!(region_thread_count(), 1));
    with_thread_count(4, || {
        let expected = if parallel_execution_available() { 4 } else { 1 };
        assert_eq!(region_thread_count(), expected);
        assert_eq!(sequential(region_thread_count), 1);
        let guard = crate::integer_elimination::ForcedFallback::engage();
        assert_eq!(region_thread_count(), 1);
        drop(guard);
        // Inside a task, the worker's pool.
        let inside = ordered_map(&[0u8; 2], WorkEstimate::heavy(), |_| region_thread_count());
        assert_eq!(inside, vec![expected; 2]);
    });
}

#[test]
fn reduction_profiling_forces_regions_inline() {
    let caller = std::thread::current().id();
    with_thread_count(4, || {
        crate::multimodular_elimination::set_reduction_profiling(true);
        assert_eq!(region_thread_count(), 1);
        let threads = threads_of_region(WorkEstimate::heavy());
        crate::multimodular_elimination::set_reduction_profiling(false);
        assert_eq!(threads, HashSet::from([caller]));
        let expected = if parallel_execution_available() { 4 } else { 1 };
        assert_eq!(region_thread_count(), expected);
    });
}

#[test]
fn stress_schedule_dispatches_small_regions() {
    let caller = std::thread::current().id();
    let threads = with_thread_count(4, || {
        with_stress_schedule(3, || {
            threads_of_region(WorkEstimate::per_item_microseconds(0))
        })
    });
    if parallel_execution_available() {
        assert!(!threads.contains(&caller));
    } else {
        assert_eq!(threads, HashSet::from([caller]));
    }
}

#[test]
fn nested_regions_keep_their_order() {
    let rows: Vec<u64> = (0..12).collect();
    let expected: Vec<Vec<u64>> = rows
        .iter()
        .map(|row| (0..row + 3).map(|column| row * 100 + column).collect())
        .collect();
    for_each_schedule(|label| {
        let result = ordered_map(&rows, WorkEstimate::heavy(), |row| {
            let columns: Vec<u64> = (0..row + 3).collect();
            ordered_map(&columns, WorkEstimate::heavy(), |column| row * 100 + column)
        });
        assert_eq!(result, expected, "{label}");
    });
}

#[test]
fn ordered_map_propagates_the_first_panic_in_input_order() {
    let items: Vec<u64> = (0..40).collect();
    for_each_schedule(|label| {
        let payload = catch_unwind(AssertUnwindSafe(|| {
            ordered_map(&items, WorkEstimate::heavy(), |&x| {
                if x == 9 || x == 31 {
                    // The later panic usually happens first.
                    std::thread::sleep(Duration::from_micros(if x == 9 { 3000 } else { 0 }));
                    panic!("item {x}");
                }
                x
            })
        }))
        .expect_err("a panic must propagate");
        assert_eq!(panic_message(payload), "item 9", "{label}");
    });
}

/// Items `0..64`; items 20, 33 and 50 succeed. Later items finish first.
fn adversarial_search(window: usize) -> FirstSuccess<(u64, bool)> {
    ordered_first_success(
        0u64..64,
        window,
        WorkEstimate::heavy(),
        |x, cancellation| {
            assert_eq!(cancellation.item_index() as u64, x);
            std::thread::sleep(Duration::from_micros((64 - x) * 40));
            let record = (x, cancellation.is_cancelled());
            if [20, 33, 50].contains(&x) {
                ItemOutcome::Success(record)
            } else {
                ItemOutcome::Failure(record)
            }
        },
    )
}

#[test]
fn first_success_is_the_first_in_input_order_under_adversarial_durations() {
    let expected: Vec<(u64, bool)> = (0..=20).map(|x| (x, false)).collect();
    for_each_schedule(|label| {
        for window in [0, 1, 2, 3, 8, 21, 64, 1000] {
            let search = adversarial_search(window);
            assert_eq!(search.success_index, Some(20), "{label}, window {window}");
            assert_eq!(search.records, expected, "{label}, window {window}");
        }
    });
}

#[test]
fn first_success_without_success_returns_every_record() {
    for_each_schedule(|label| {
        for window in [0, 1, 5, 100] {
            let search = ordered_first_success(0u64..37, window, WorkEstimate::heavy(), |x, _| {
                ItemOutcome::Failure(x * 2)
            });
            assert_eq!(search.success_index, None, "{label}");
            assert_eq!(search.records, (0..37).map(|x| x * 2).collect::<Vec<_>>());
        }
        let empty = ordered_first_success(
            std::iter::empty::<u64>(),
            4,
            WorkEstimate::heavy(),
            |x, _| ItemOutcome::Success(x),
        );
        assert_eq!(empty.records, Vec::<u64>::new());
        assert_eq!(empty.success_index, None);
    });
}

#[test]
fn speculative_items_see_the_cancellation_watermark() {
    // Item 0 succeeds at once; items after it wait for the watermark (bounded).
    let observed = AtomicUsize::new(0);
    let search = with_thread_count(4, || {
        ordered_first_success(0u64..4, 4, WorkEstimate::heavy(), |x, cancellation| {
            if x == 0 {
                return ItemOutcome::Success(x);
            }
            let deadline = Instant::now() + Duration::from_secs(10);
            while !cancellation.is_cancelled() && Instant::now() < deadline {
                std::thread::yield_now();
            }
            if cancellation.is_cancelled() {
                observed.fetch_add(1, Ordering::Relaxed);
            }
            ItemOutcome::Failure(x)
        })
    });
    assert_eq!(search.records, [0]);
    assert_eq!(search.success_index, Some(0));
    let observed = observed.into_inner();
    if parallel_execution_available() {
        assert_eq!(observed, 3);
    } else {
        assert_eq!(
            observed, 0,
            "the sequential loop never evaluates later items"
        );
    }
}

#[test]
fn first_success_panics_follow_input_order() {
    for_each_schedule(|label| {
        // A panic after the first success is speculative and discarded.
        let search = ordered_first_success(0u64..30, 8, WorkEstimate::heavy(), |x, _| {
            if x == 7 {
                panic!("item {x}");
            }
            if x == 5 {
                std::thread::sleep(Duration::from_millis(2));
                return ItemOutcome::Success(x);
            }
            ItemOutcome::Failure(x)
        });
        assert_eq!(search.success_index, Some(5), "{label}");
        // A panic before the first success propagates.
        let payload = catch_unwind(AssertUnwindSafe(|| {
            ordered_first_success(0u64..30, 8, WorkEstimate::heavy(), |x, _| {
                if x == 2 {
                    std::thread::sleep(Duration::from_millis(2));
                    panic!("item {x}");
                }
                if x == 5 {
                    return ItemOutcome::Success(x);
                }
                ItemOutcome::Failure(x)
            })
        }))
        .expect_err("a panic before the success must propagate");
        assert_eq!(panic_message(payload), "item 2", "{label}");
    });
}

#[test]
fn first_success_pulls_items_lazily() {
    // The sequential loop pulls exactly up to the success; windows pull at most one
    // window past it.
    for (threads, window, limit) in [(1, 8, 6), (4, 8, 16), (4, 3, 9)] {
        let pulled = AtomicUsize::new(0);
        let items = (0u64..1000).inspect(|_| {
            pulled.fetch_add(1, Ordering::Relaxed);
        });
        let search = with_thread_count(threads, || {
            ordered_first_success(items, window, WorkEstimate::heavy(), |x, _| {
                if x == 5 {
                    ItemOutcome::Success(x)
                } else {
                    ItemOutcome::Failure(x)
                }
            })
        });
        assert_eq!(search.success_index, Some(5));
        let pulled = pulled.into_inner();
        assert!(
            pulled >= 6 && pulled <= limit,
            "{threads} threads: {pulled}"
        );
    }
}

#[test]
fn thread_counts_parse_and_display() {
    assert_eq!("auto".parse::<ThreadCount>(), Ok(ThreadCount::Automatic));
    assert_eq!(
        " 4 ".parse::<ThreadCount>(),
        Ok(ThreadCount::Fixed(NonZeroUsize::new(4).unwrap()))
    );
    assert_eq!(
        "1024".parse::<ThreadCount>().map(ThreadCount::resolve),
        Ok(1024)
    );
    for bad in ["0", "1025", "", "four", "-1", "Auto"] {
        let error = bad.parse::<ThreadCount>().expect_err(bad);
        assert_eq!(error.text, bad);
        assert!(error.to_string().contains("between 1 and 1024"));
    }
    assert_eq!(ThreadCount::Automatic.to_string(), "auto");
    assert_eq!("12".parse::<ThreadCount>().unwrap().to_string(), "12");
    let automatic = ThreadCount::Automatic.resolve();
    assert!((1..=MAXIMUM_THREAD_COUNT).contains(&automatic));
}

#[test]
fn the_pool_size_is_fixed_once_built() {
    // The only test that touches the process-wide configuration.
    let too_many = ThreadCount::Fixed(NonZeroUsize::new(MAXIMUM_THREAD_COUNT + 1).unwrap());
    assert_eq!(
        set_thread_count(too_many),
        Err(ThreadCountError::TooManyThreads {
            requested_threads: MAXIMUM_THREAD_COUNT + 1
        })
    );
    let three = ThreadCount::Fixed(NonZeroUsize::new(3).unwrap());
    let five = ThreadCount::Fixed(NonZeroUsize::new(5).unwrap());
    assert_eq!(set_thread_count(five), Ok(()));
    assert_eq!(set_thread_count(three), Ok(()));
    if !parallel_execution_available() {
        assert_eq!(thread_count(), 1);
        return;
    }
    assert_eq!(thread_count(), 3);
    // The first region outside a scoped count builds the pool with three threads.
    let used = threads_of_region(WorkEstimate::heavy());
    assert!(!used.is_empty() && used.len() <= 3, "{used:?}");
    assert_eq!(set_thread_count(three), Ok(()));
    let error = set_thread_count(five).expect_err("the pool exists");
    assert_eq!(
        error,
        ThreadCountError::PoolAlreadyBuilt {
            pool_threads: 3,
            requested_threads: 5
        }
    );
    assert!(error.to_string().contains("already runs 3 threads"));
    assert_eq!(thread_count(), 3);
}

#[test]
fn interruption_flag_is_scoped_and_reaches_every_task() {
    assert!(!interruption_requested());
    let flag = InterruptionFlag::new();
    with_interruption_flag(&flag, || assert!(!interruption_requested()));
    flag.request_interruption();
    assert!(flag.clone().is_interruption_requested());
    assert!(!interruption_requested(), "only inside the scope");
    let quiet = InterruptionFlag::new();
    with_interruption_flag(&flag, || {
        assert!(interruption_requested());
        // The innermost flag applies, and the outer one is restored after it.
        with_interruption_flag(&quiet, || assert!(!interruption_requested()));
        assert!(interruption_requested());
    });
    let unwound = catch_unwind(AssertUnwindSafe(|| {
        with_interruption_flag(&flag, || panic!("unwinds out of the scope"))
    }));
    assert!(unwound.is_err());
    assert!(!interruption_requested(), "restored on unwinding");

    let items: Vec<usize> = (0..64).collect();
    for_each_schedule(|schedule| {
        for (requested, expected) in [(&flag, true), (&quiet, false)] {
            with_interruption_flag(requested, || {
                let seen = ordered_map(&items, WorkEstimate::heavy(), |_| {
                    // Nested regions inherit the flag from the task that entered them.
                    interruption_requested()
                        && ordered_map(&[0u8, 1], WorkEstimate::heavy(), |_| {
                            interruption_requested()
                        })
                        .into_iter()
                        .all(|seen| seen)
                });
                assert!(seen.iter().all(|&seen| seen == expected), "{schedule}");
                let with_state = ordered_map_with_state(
                    &items,
                    WorkEstimate::heavy(),
                    || (),
                    |_, _| interruption_requested(),
                );
                assert!(
                    with_state.iter().all(|&seen| seen == expected),
                    "{schedule}"
                );
                let search = ordered_first_success(0..16usize, 0, WorkEstimate::heavy(), |_, _| {
                    ItemOutcome::Failure(interruption_requested())
                });
                assert!(
                    search.records.iter().all(|&seen| seen == expected),
                    "{schedule}"
                );
            });
            // Tasks outside a scope see no flag, even on workers that ran scoped tasks.
            let outside = ordered_map(&items, WorkEstimate::heavy(), |_| interruption_requested());
            assert!(outside.iter().all(|&seen| !seen), "{schedule}");
        }
    });
}
