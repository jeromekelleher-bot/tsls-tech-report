"""Admission estimates for the pinned December primary queue, in GiB."""


def estimate(name, cap):
    if name.startswith("100000-"):
        return min(cap, 6)
    if name.endswith("/imputation-tsls"):
        return min(cap, 8 if name.startswith("chr2-left") else 12)
    if name.startswith("replay/"):
        return {16: 10, 24: 19, 48: 24}.get(cap, cap)
    return {24: 11, 32: 15, 40: 19}.get(cap, cap)


def capacity(available, primary):
    """Reserve observed peaks and expected growth even during low usage."""
    growth = 0
    for name, cap, current, peak in primary:
        growth += max(estimate(name, cap), peak, current) - current
    return available - growth - 40


def priority(name, cap, heavy):
    if name.endswith(("score", "contrast")):
        return 0
    if cap == 48 and heavy < 2:
        return 1
    if cap <= 16:
        return 2
    if not name.startswith("replay/"):
        return 3
    return 4 if cap < 48 else 5


def first_limit(name, original):
    """Use lower first limits for repeatable batches and scoring stages."""
    if name.startswith("replay/"):
        if original == 48:
            if "chr2-left" in name:
                return 22
            return 32 if "chr2-right" in name else 28
        if original == 24:
            return 20 if "chr2-right" in name else 16
        if original == 16:
            return 12
    if name.endswith(("score", "contrast")):
        return min(original, 10)
    return original


def retry_limit(name, original, attempted, scope, journal):
    """Allow one escalation only for a confirmed OOM in the exact scope."""
    expected = f"{scope}: Failed with result 'oom-kill'."
    if (
        attempted == first_limit(name, original)
        and attempted < original
        and expected in journal.splitlines()
    ):
        return original
    return None
