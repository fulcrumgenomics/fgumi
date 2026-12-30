//! A memory allowance a serial source shares with the steps that decode its
//! items, on top of the byte bounds of the queues between them.

use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

/// Estimated memory allowance shared by every item admitted from one source.
/// Only the serial source acquires; later steps release without blocking.
#[derive(Debug)]
pub struct DecodeBudget {
    limit: u64,
    used: AtomicU64,
}

impl DecodeBudget {
    /// An allowance of `limit` bytes.
    #[must_use]
    pub fn new(limit: u64) -> Arc<Self> {
        Arc::new(Self { limit, used: AtomicU64::new(0) })
    }

    /// Charge `bytes`, or `None` while the allowance is taken. An item larger
    /// than the whole allowance is admitted only while nothing else is:
    /// otherwise it could never run. Items must be admitted in the order they
    /// are consumed, so that a held lease never waits on one not yet granted.
    #[must_use]
    pub fn try_acquire(self: &Arc<Self>, bytes: u64) -> Option<DecodeLease> {
        let used = self.used.load(Ordering::Acquire);
        if used != 0 && bytes > self.limit.saturating_sub(used) {
            return None;
        }
        self.used.fetch_add(bytes, Ordering::AcqRel);
        Some(DecodeLease { budget: Arc::clone(self), bytes })
    }

    /// Bytes currently charged.
    #[must_use]
    pub fn used(&self) -> u64 {
        self.used.load(Ordering::Acquire)
    }
}

/// One item's charge against a [`DecodeBudget`], returned on drop.
#[derive(Debug)]
pub struct DecodeLease {
    budget: Arc<DecodeBudget>,
    bytes: u64,
}

impl DecodeLease {
    /// Return all but `bytes` of the charge, once the item is known to take less.
    /// A charge never grows.
    pub fn shrink_to(&mut self, bytes: u64) {
        let returned = self.bytes.saturating_sub(bytes);
        self.bytes -= returned;
        self.budget.used.fetch_sub(returned, Ordering::Release);
    }
}

impl Drop for DecodeLease {
    fn drop(&mut self) {
        self.budget.used.fetch_sub(self.bytes, Ordering::Release);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[rstest::rstest]
    #[case::fits(4, 6, true)]
    #[case::does_not_fit(4, 7, false)]
    #[case::oversized_while_busy(4, 11, false)]
    #[case::oversized_while_idle(0, 11, true)]
    fn admits_within_the_allowance_or_alone(
        #[case] held: u64,
        #[case] bytes: u64,
        #[case] admitted: bool,
    ) {
        let budget = DecodeBudget::new(10);
        let first = budget.try_acquire(held).expect("an idle budget admits");
        let second = budget.try_acquire(bytes);
        assert_eq!(second.is_some(), admitted);
        drop((first, second));
        assert_eq!(budget.used(), 0, "leases return their charge");
    }

    #[rstest::rstest]
    #[case::smaller(3, 3)]
    #[case::never_grows(9, 8)]
    fn shrinking_returns_the_difference(#[case] bytes: u64, #[case] charged: u64) {
        let budget = DecodeBudget::new(10);
        let mut lease = budget.try_acquire(8).unwrap();
        lease.shrink_to(bytes);
        assert_eq!(budget.used(), charged);
        drop(lease);
        assert_eq!(budget.used(), 0);
    }
}
