//! Workers of a par_map that have run out of jobs join the long jobs still running.
//!
//! A long job offers itself with Crew::offer and does its work as it would alone; idle workers call Share::help on it
//! until it has nothing left to hand out. What a job hands out must not depend on who does it.

use super::orf::Aligner;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Condvar, Mutex, MutexGuard};

pub trait Share: Sync {
    /// Is there a part to take now?
    fn open(&self) -> bool;
    fn help(&self, al: &mut Aligner);
}

struct Offer { job: *const (dyn Share + 'static), inside: usize, id: usize }
// the job outlives its offer: Crew::offer returns only once no helper is inside
unsafe impl Send for Offer {}

#[derive(Default)]
struct State { offers: Vec<Offer>, busy: usize, ids: usize }

#[derive(Default)]
pub struct Crew {
    st: Mutex<State>,
    cv: Condvar,
    idle: AtomicUsize,
    /// a worker panicked: nobody waits for its part
    failed: AtomicBool,
}

impl Crew {
    pub fn new(workers: usize) -> Crew { Crew { st: Mutex::new(State { busy: workers, ..Default::default() }), ..Default::default() } }

    fn lock(&self) -> MutexGuard<'_, State> { self.st.lock().unwrap_or_else(|e| e.into_inner()) }

    pub fn failed(&self) -> bool { self.failed.load(Ordering::Relaxed) }

    /// New parts to take in a job already on offer.
    pub fn ring(&self) {
        if self.idle.load(Ordering::SeqCst) > 0 { drop(self.lock()); self.cv.notify_all(); }
    }

    /// Run `body` with `job` on offer; back when it is done and every helper has left.
    pub fn offer<R>(&self, job: &dyn Share, body: impl FnOnce() -> R) -> R {
        struct Withdraw<'a>(&'a Crew, usize);
        impl Drop for Withdraw<'_> {
            fn drop(&mut self) {
                if std::thread::panicking() { self.0.failed.store(true, Ordering::Relaxed); }
                let mut g = self.0.lock();
                loop {
                    let at = g.offers.iter().position(|o| o.id == self.1).unwrap();
                    if g.offers[at].inside == 0 { g.offers.swap_remove(at); return; }
                    // closed to newcomers: open() of a finished job is false
                    g = self.0.cv.wait(g).unwrap_or_else(|e| e.into_inner());
                }
            }
        }
        // only the lifetime is dropped, see Offer
        let job: *const (dyn Share + 'static) = unsafe { std::mem::transmute::<*const (dyn Share + '_), _>(job) };
        let id = { let mut g = self.lock(); g.ids += 1; let id = g.ids; g.offers.push(Offer { job, inside: 0, id }); id };
        let _back = Withdraw(self, id);
        if self.idle.load(Ordering::SeqCst) > 0 { self.cv.notify_all(); }
        body()
    }

    /// A worker's part: its own jobs, then help until every worker is through with its own.
    pub fn work(&self, al: &mut Aligner, own: impl FnOnce(&mut Aligner)) {
        struct Done<'a>(&'a Crew);
        impl Drop for Done<'_> {
            fn drop(&mut self) {
                if std::thread::panicking() { self.0.failed.store(true, Ordering::Relaxed); }
                let mut g = self.0.lock();
                g.busy -= 1;
                if g.busy == 0 || std::thread::panicking() { self.0.cv.notify_all(); }
            }
        }
        { let _d = Done(self); own(al); }
        struct Leave<'a>(&'a Crew, usize);
        impl Drop for Leave<'_> {
            fn drop(&mut self) {
                if std::thread::panicking() { self.0.failed.store(true, Ordering::Relaxed); }
                let mut g = self.0.lock();
                if let Some(o) = g.offers.iter_mut().find(|o| o.id == self.1) { o.inside -= 1; }
                self.0.cv.notify_all();
            }
        }
        self.idle.fetch_add(1, Ordering::SeqCst);
        let mut g = self.lock();
        while g.busy > 0 && !self.failed() {
            // the job with the fewest helpers
            let next = g.offers.iter_mut().filter(|o| unsafe { (*o.job).open() }).min_by_key(|o| o.inside).map(|o| { o.inside += 1; (o.job, o.id) });
            let Some((job, id)) = next else { g = self.cv.wait(g).unwrap_or_else(|e| e.into_inner()); continue };
            drop(g);
            { let _l = Leave(self, id); unsafe { (*job).help(al) }; }
            g = self.lock();
        }
        self.idle.fetch_sub(1, Ordering::SeqCst);
    }
}