//! A table filled in blocks of rows, each block tile by tile, that idle workers may take blocks of.
//!
//! A tile may read what the block before it wrote in the same tile and what its own block wrote in earlier ones, so
//! every number is worked out from the same numbers in the same order, whoever does it.

use super::crew::{Crew, Share};
use super::orf::Aligner;
use std::sync::atomic::{AtomicUsize, Ordering};

pub struct Grid<'a, F> {
    blocks: usize,
    /// what fills block b: Turn::wait before each tile, Turn::done after it; the Vec is the worker's own
    fill: F,
    next: AtomicUsize,
    /// per block, the tiles done
    done: Vec<Counter>,
    through: AtomicUsize,
    crew: Option<&'a Crew>,
}
/// On a cache line of its own.
#[repr(align(64))]
struct Counter(AtomicUsize);

pub struct Turn<'a> { above: Option<&'a AtomicUsize>, own: &'a AtomicUsize, crew: Option<&'a Crew> }

fn wait_for(at: &AtomicUsize, n: usize, crew: Option<&Crew>) {
    let mut spins = 0u32;
    while at.load(Ordering::Acquire) < n {
        spins += 1;
        if spins < 200 { std::hint::spin_loop(); } else {
            if crew.is_some_and(|c| c.failed()) { panic!("another exonfill worker panicked"); }
            std::thread::yield_now();
        }
    }
}

impl Turn<'_> {
    /// Until the block before has done tile c.
    pub fn wait(&self, c: usize) { if let Some(a) = self.above { wait_for(a, c + 1, self.crew); } }
    pub fn done(&self, c: usize) { self.own.store(c + 1, Ordering::Release); }
}

impl<F: Fn(usize, &Turn, &mut Vec<f32>) + Sync> Grid<'_, F> {
    /// Fill every block, with the crew's idle workers if there is one.
    pub fn run(blocks: usize, crew: Option<&Crew>, fill: F) {
        if blocks == 0 { return; }
        let g = Grid { blocks, fill, next: AtomicUsize::new(0), done: (0..blocks).map(|_| Counter(AtomicUsize::new(0))).collect(), through: AtomicUsize::new(0), crew };
        match crew {
            Some(c) if blocks > 1 => c.offer(&g, || { g.take(); wait_for(&g.through, blocks, crew); }),
            _ => g.take(),
        }
    }
    /// Take blocks until none is left.
    fn take(&self) {
        let mut own = Vec::new();
        loop {
            let b = self.next.fetch_add(1, Ordering::Relaxed);
            if b >= self.blocks { return; }
            (self.fill)(b, &Turn { above: b.checked_sub(1).map(|a| &self.done[a].0), own: &self.done[b].0, crew: self.crew }, &mut own);
            self.through.fetch_add(1, Ordering::Release);
        }
    }
}

impl<F: Fn(usize, &Turn, &mut Vec<f32>) + Sync> Share for Grid<'_, F> {
    fn open(&self) -> bool { self.next.load(Ordering::Relaxed) < self.blocks }
    fn help(&self, _: &mut Aligner) { self.take() }
}