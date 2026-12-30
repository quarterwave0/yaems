//! How much of the machine a call may use.
use std::cell::Cell;
use std::sync::{Condvar, Mutex};
use std::time::{Duration, Instant};

thread_local! {
    /// Set on the threads of calls that asked to leave the GPU alone.
    static NO_GPU: Cell<bool> = const { Cell::new(false) };
}

pub fn gpu_allowed() -> bool {
    !NO_GPU.get()
}

/// Threads that work started here will use.
pub fn threads() -> usize {
    rayon::current_num_threads()
}

/// A setting from the environment; empty is as good as not set.
pub fn setting(name: &str) -> Option<String> {
    std::env::var(name).ok().map(|v| v.trim().to_owned()).filter(|v| !v.is_empty())
}

/// Whether YAEMS_GPU allows one.
pub fn gpu_wanted() -> Option<bool> {
    match setting("YAEMS_GPU").map(|v| v.to_lowercase()).as_deref() {
        None | Some("1" | "true" | "yes" | "on") => Some(true),
        Some("0" | "false" | "no" | "off") => Some(false),
        _ => None,
    }
}

/// Keep to YAEMS_THREADS, if set, in everything this process does. An error if a limit that someone
/// set cannot be read: to go on without it could take the whole machine.
pub fn limit() -> Result<(), String> {
    if let Some(v) = setting("YAEMS_MEMORY").filter(|v| !v.parse::<f64>().is_ok_and(|n| n > 0.0)) {
        return Err(format!("YAEMS_MEMORY is \"{v}\"; give the GB that may be used as a plain number, like 4"));
    }
    if let Some(v) = setting("YAEMS_CACHE_MB").filter(|v| v.parse::<u64>().is_err()) {
        return Err(format!("YAEMS_CACHE_MB is \"{v}\"; give the MB that results may take on disk as a whole number, like 1000"));
    }
    if gpu_wanted().is_none() {
        return Err("YAEMS_GPU is 0 to do without the GPU, or 1".into());
    }
    if let Some(v) = setting("YAEMS_THREADS") {
        let n = v.parse().map_err(|_| format!("YAEMS_THREADS is \"{v}\"; give a whole number, like 4"))?;
        // Fails only if work has already begun, and this comes first. 0 means all.
        let _ = rayon::ThreadPoolBuilder::new().num_threads(n).build_global();
    }
    Ok(())
}

/// Run on at most that many threads, never more than the process may use, and with or without GPU.
pub fn within<T: Send>(most: Option<usize>, gpu: bool, f: impl FnOnce() -> T + Send) -> Result<T, String> {
    if most == Some(0) {
        return Err(format!("threads must be 1 or more; leave it out to use all {}", threads()));
    }
    let n = most.unwrap_or(usize::MAX).min(threads());
    if n == threads() && gpu {
        return Ok(f());
    }
    let pool = rayon::ThreadPoolBuilder::new().num_threads(n).start_handler(move |_| NO_GPU.set(!gpu)).build().map_err(|e| format!("cannot start {n} threads: {e}"))?;
    Ok(pool.install(f))
}

/// GB of memory a solve may take now: YAEMS_MEMORY if set, and always less than what is free, as
/// several YAEMS and everything else on the machine share it.
pub fn memory() -> f64 {
    let most = setting("YAEMS_MEMORY").and_then(|n| n.parse().ok()).filter(|n| *n > 0.0).unwrap_or(f64::MAX);
    free().map_or(most, |f| most.min(0.7 * f))
}

/// Whether YAEMS_MEMORY is what limits that, and not what is free.
pub fn capped() -> bool {
    let most = setting("YAEMS_MEMORY").and_then(|n| n.parse().ok()).filter(|n| *n > 0.0);
    most.is_some_and(|m: f64| free().is_none_or(|f| m <= 0.7 * f))
}

/// GB that anything may take however little memory is free.
pub const ALWAYS: f64 = 0.5;

/// GB promised to work under way in this process.
static TAKEN: Mutex<f64> = Mutex::new(0.0);
static GIVEN_BACK: Condvar = Condvar::new();

/// Memory set aside for a piece of work until dropped.
pub struct Room(f64);

impl Drop for Room {
    fn drop(&mut self) {
        *TAKEN.lock().unwrap() -= self.0;
        GIVEN_BACK.notify_all();
    }
}

/// Set aside `gb` of memory. Calls run side by side, and each may fit alone but not all together, so
/// this waits for others to finish, at most until `late`. Err with the GB there are if it does not fit
/// even alone, and without if it was late.
/// Must not be called from several threads of one call, which would wait for each other.
pub fn reserve(gb: f64, late: &dyn Fn() -> bool) -> Result<Room, Option<f64>> {
    let mut taken = TAKEN.lock().unwrap();
    loop {
        // What others have filled is no longer free either, so this is on the safe side.
        let has = memory();
        let alone = *taken < 1e-9;
        if *taken + gb <= has.max(ALWAYS) {
            *taken += gb;
            return Ok(Room(gb));
        }
        if alone || late() {
            return Err(alone.then_some(has));
        }
        taken = GIVEN_BACK.wait_timeout(taken, Duration::from_millis(200)).unwrap().0;
    }
}

/// GB that can be had without swapping, if the system says.
#[cfg(target_os = "macos")]
fn free() -> Option<f64> {
    unsafe extern "C" {
        fn sysctlbyname(name: *const std::ffi::c_char, old: *mut std::ffi::c_void, len: *mut usize, new: *mut std::ffi::c_void, n: usize) -> i32;
    }
    let get = |name: &std::ffi::CStr| {
        let (mut v, mut len) = (0u64, 8);
        // SAFETY: at most `len` bytes are written to `v`; shorter integers fill its low bytes.
        (unsafe { sysctlbyname(name.as_ptr(), (&raw mut v).cast(), &mut len, std::ptr::null_mut(), 0) } == 0).then_some(v as f64)
    };
    // The level is the share of memory that is free or can be freed, in percent.
    Some(get(c"hw.memsize")? * 1e-9 * get(c"kern.memorystatus_level")? * 1e-2)
}

#[cfg(target_os = "linux")]
fn free() -> Option<f64> {
    let s = std::fs::read_to_string("/proc/meminfo").ok()?;
    let kb: f64 = s.lines().find_map(|l| l.strip_prefix("MemAvailable:"))?.trim().trim_end_matches("kB").trim().parse().ok()?;
    Some(kb * 1.024e-6)
}

#[cfg(windows)]
fn free() -> Option<f64> {
    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn GlobalMemoryStatusEx(status: *mut [u64; 8]) -> i32;
    }
    // MEMORYSTATUSEX: its size and the load as two u32, then total and available physical memory.
    let mut s = [64u64, 0, 0, 0, 0, 0, 0, 0];
    // SAFETY: the struct is 64 bytes, as its first field says.
    (unsafe { GlobalMemoryStatusEx(&mut s) } != 0).then_some(s[2] as f64 * 1e-9)
}

#[cfg(not(any(target_os = "macos", target_os = "linux", windows)))]
fn free() -> Option<f64> {
    None
}

/// At most this many pieces of work go side by side: more finish hardly sooner.
const ABREAST: usize = 4;

/// Do this for each, as many side by side as fit in memory with about `gb` each: what waits for memory
/// already holds some. Should one need more after all, it takes turns by `reserve`. Each has a thread
/// of its own, as separate calls have: one of rayon's that waits may hold up the very work it waits for.
pub fn side_by_side<T: Sync, R: Send>(list: &[T], gb: f64, one: impl Fn(&T) -> R + Sync) -> Vec<R> {
    let fit = (memory().max(ALWAYS) / gb) as usize;
    let most = ABREAST.min(threads() / 2).min(fit).max(1);
    // Threads set aside for this call are shared out. Else all draw on the same.
    let own = rayon::current_thread_index().is_some();
    let (gpu, one) = (gpu_allowed(), &one);
    let mut out = vec![];
    for l in list.chunks(most) {
        if let [x] = l {
            out.push(one(x));
            continue;
        }
        let share = own.then(|| (threads() / l.len()).max(1));
        out.extend(std::thread::scope(|s| {
            let all: Vec<_> = l.iter().map(|x| s.spawn(move || within(share, gpu, || one(x)))).collect();
            all.into_iter().map(|t| t.join().unwrap_or_else(|e| std::panic::resume_unwind(e)).expect("a share of the threads")).collect::<Vec<R>>()
        }));
    }
    out
}

thread_local! {
    /// When the call that runs on this thread must be done.
    static UNTIL: Cell<Option<Instant>> = const { Cell::new(None) };
}

/// Puts back what held before when dropped, as a thread that waits may run another call meanwhile.
pub struct Until(Option<Instant>);

impl Drop for Until {
    fn drop(&mut self) {
        UNTIL.set(self.0);
    }
}

/// Work on this thread that asks `in_time` gives up at `t`.
pub fn until(t: Option<Instant>) -> Until {
    Until(UNTIL.replace(t))
}

/// That time, for work handed to other threads, which may have another call's.
pub fn deadline() -> Option<Instant> {
    UNTIL.get()
}

/// For steps whose time is not known beforehand, such as meshing.
pub fn in_time() -> Result<(), String> {
    if UNTIL.get().is_some_and(|t| Instant::now() > t) { Err("needs about the whole of max_s to mesh this copper. Raise max_s, or leave out copper far from the ports".into()) } else { Ok(()) }
}

/// How many times faster than one thread: they share memory, and some cores are slower.
pub fn speedup(threads: usize) -> f64 {
    let n = threads as f64;
    n / (1.0 + 0.13 * (n - 1.0))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn free_memory_is_known() {
        let f = free().unwrap();
        println!("{f:.1} GB free");
        assert!((0.01..100_000.0).contains(&f));
    }

    /// Eight calls at once once took eight times the memory that each had found free.
    #[test]
    fn work_that_fits_only_alone_takes_turns() {
        use std::sync::atomic::{AtomicUsize, Ordering::SeqCst};
        let (now, most) = (AtomicUsize::new(0), AtomicUsize::new(0));
        std::thread::scope(|s| {
            for _ in 0..4 {
                s.spawn(|| {
                    let _room = reserve(0.7 * ALWAYS.max(memory()), &|| false).unwrap_or_else(|_| panic!("fits alone"));
                    most.fetch_max(now.fetch_add(1, SeqCst) + 1, SeqCst);
                    std::thread::sleep(Duration::from_millis(20));
                    now.fetch_sub(1, SeqCst);
                });
            }
        });
        assert_eq!(most.load(SeqCst), 1);
        // Waits for other tests first, as only alone it is known never to fit.
        assert!(reserve(1e9, &|| false).is_err_and(|has| has.is_some()));
        // Late is not too large: it would have fitted alone.
        let _other = reserve(0.7 * ALWAYS.max(memory()), &|| false).unwrap_or_else(|_| panic!("fits alone"));
        assert!(reserve(0.7 * ALWAYS.max(memory()), &|| true).is_err_and(|has| has.is_none()));
    }

    /// Each needs more than half the memory and works on many threads while the others wait for it.
    #[test]
    fn side_by_side_they_wait_for_memory_and_keep_to_their_share() {
        use rayon::prelude::*;
        let list: Vec<usize> = (0..10).collect();
        for (most, gpu) in [(None, true), (Some(4), true), (None, false), (Some(1), false)] {
            let all = within(most, gpu, || {
                let n = threads();
                // Said to need little, so that they start together all the same.
                side_by_side(&list, 1e-3, |i| {
                    let _room = reserve(0.7 * ALWAYS.max(memory()), &|| false).unwrap_or_else(|_| panic!("fits alone"));
                    let sum: usize = (0..64usize).into_par_iter().map(|k| { std::thread::sleep(Duration::from_micros(100)); k * usize::from(gpu_allowed() == gpu) }).sum();
                    (*i, sum, threads() <= n)
                })
            });
            assert_eq!(all.unwrap(), list.iter().map(|i| (*i, 2016, true)).collect::<Vec<_>>());
        }
    }

    /// Work for one call, picked up by a thread that waits in another, once went by the other's time.
    #[test]
    fn each_call_has_its_own_deadline() {
        let _late = until(Some(Instant::now() - Duration::from_secs(1)));
        assert!(in_time().is_err());
        {
            let _other = until(Some(Instant::now() + Duration::from_secs(60)));
            assert!(in_time().is_ok() && deadline().is_some());
        }
        assert!(in_time().is_err());
    }

    #[test]
    fn calls_keep_to_their_share() {
        use rayon::prelude::*;
        let seen = |most, gpu| within(most, gpu, || (threads(), (0..64).into_par_iter().all(|_| gpu_allowed() == gpu)));
        assert_eq!(seen(Some(1), true), Ok((1, true)));
        assert_eq!(seen(Some(1), false), Ok((1, true)));
        assert_eq!(seen(None, false), Ok((threads(), true)));
        assert_eq!(seen(Some(9999), true), Ok((threads(), true)));
        assert!(seen(Some(0), true).is_err());
        assert!(gpu_allowed());
    }
}
