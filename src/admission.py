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
    return available - growth - 76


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
