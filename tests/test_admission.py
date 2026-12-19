import admission


class TestAdmission:
    def test_growth(self):
        primary = [
            ("replay/a", 48, 4, 5),
            ("replay/b", 16, 8, 13),
            ("other", 6, 6, 6),
        ]
        assert admission.capacity(110, primary) == 9
        assert admission.capacity(90, primary) < 0

    def test_interleave(self):
        small = admission.priority("replay/a", 16, 1)
        assert admission.priority("replay/b", 48, 1) < small
        assert admission.priority("replay/b", 48, 2) > small
        assert admission.priority("arm/score", 6, 1) == 0

    def test_unknown_cap(self):
        assert admission.estimate("other", 17) == 17
