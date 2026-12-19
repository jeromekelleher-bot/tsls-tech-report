import admission


class TestAdmission:
    def test_growth(self):
        primary = [
            ("replay/a", 48, 4, 5),
            ("replay/b", 16, 8, 13),
            ("other", 6, 6, 6),
        ]
        assert admission.capacity(74, primary) == 9
        assert admission.capacity(54, primary) < 0

    def test_interleave(self):
        small = admission.priority("replay/a", 16, 1)
        assert admission.priority("replay/b", 48, 1) < small
        assert admission.priority("replay/b", 48, 2) > small
        assert admission.priority("arm/score", 6, 1) == 0

    def test_unknown_cap(self):
        assert admission.estimate("other", 17) == 17

    def test_initial_limits(self):
        assert admission.first_limit("replay/chr2-left", 16) == 12
        assert admission.first_limit("replay/chr2-right", 24) == 20
        assert admission.first_limit("replay/chr3-right", 24) == 16
        assert admission.first_limit("replay/chr2-right", 48) == 32
        assert admission.first_limit("replay/chr2-left", 48) == 22
        assert admission.first_limit("replay/chr3-left", 48) == 28
        assert admission.first_limit("arm/joint-tsls", 40) == 40
        assert admission.first_limit("arm/score", 20) == 10
        assert admission.first_limit("arm/score", 6) == 6

    def test_retry(self):
        def retry(limit, journal):
            return admission.retry_limit("replay/chr2-left", 16, limit, "a.scope", journal)

        oom = "a.scope: Failed with result 'oom-kill'."
        assert retry(12, oom) == 16
        assert retry(16, oom) is None
        assert retry(12, oom.replace("a.scope", "other.scope")) is None
        assert retry(12, oom.replace("oom-kill", "exit-code")) is None
        assert retry(12, "") is None
