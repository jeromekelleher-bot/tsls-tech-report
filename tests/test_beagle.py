import gzip
from types import SimpleNamespace

import numpy as np
import pytest
import tskit

import beagle


class TestBeagle:
    @pytest.fixture
    def panel(self):
        tables = tskit.TableCollection(1000)
        for _ in range(10):
            tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE)
        root = tables.nodes.add_row(time=1)
        for child in range(root):
            tables.edges.add_row(0, 1000, root, child)
        for j in range(100):
            site = tables.sites.add_row(j + 1, "C")
            tables.mutations.add_row(site, j % 10, "A")
        ts = tables.tree_sequence()
        return SimpleNamespace(
            canadian=False,
            arm="chr2-left-t24",
            ts=ts,
            truth=1 - ts.genotype_matrix()[:, :4],
            alleles=np.tile(["A", "C"], (100, 1)),
            typed=np.arange(100) % 2 == 0,
            observed=None,
            cm=np.arange(100) / 10,
        )

    def test_export(self, panel, tmp_path):
        beagle.export_all(panel, tmp_path)

        def records(name):
            with (tmp_path / f"{name}.vcf").open() as f:
                return [line.split() for line in f if not line.startswith("#")]

        assert len(records("phasing")) == 100
        assert len(records("joint")) == 50
        assert records("ref")[0][9:] == ["0|1", "1|1", "1|1", "1|1", "1|1"]
        assert records("imputation")[0][9:] == ["0|1", "1|1"]
        assert records("joint")[0][9:] == ["0/1", "1/1"]
        panel.observed = np.full((100, 2), -1)
        beagle.export(panel, "joint", tmp_path)
        assert records("joint")[0][9:] == ["./.", "./."]

    def test_read(self, panel, tmp_path):
        beagle.export(panel, "imputation", tmp_path)
        output = tmp_path / "imputation-beagle.vcf.gz"
        with gzip.open(output, "wt") as f:
            print("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT Q0 Q1", file=f)
            for j, h in enumerate(panel.truth):
                info = "." if panel.typed[j] else "IMP"
                calls = [f"{a}|{b}:{a + b}:{a}:{b}" for a, b in h.reshape(2, 2)]
                print(
                    2,
                    j + 1,
                    ".",
                    "A",
                    "C",
                    ".",
                    "PASS",
                    info,
                    "GT:DS:AP1:AP2",
                    *calls,
                    file=f,
                )
        result = beagle.read(panel, "imputation", tmp_path)
        np.testing.assert_array_equal(result["probabilities"], panel.truth)
        panel.alleles[0] = ["C", "A"]
        with pytest.raises(ValueError, match="marker"):
            beagle.read(panel, "imputation", tmp_path)

    def test_tuned(self, panel, tmp_path, monkeypatch):
        monkeypatch.setattr(beagle.rice, "write_map", lambda arm, path: None)
        beagle.export_all(panel, tmp_path, tuned=True)
        assert not (tmp_path / "ref.vcf").exists()
        for task in ("phasing", "imputation", "joint"):
            command = beagle.java_command(tmp_path, task)
            assert "chrom=2:1-100" in command
            assert "em=false" in command
            assert "seed=73" in command
            assert "ne=3000000" in command
            assert ("impute=false" in command) == (task == "phasing")
            assert ("ap=true" in command) == (task == "imputation")
            assert any(item.endswith("donors.bref3") for item in command)
            with (tmp_path / f"{task}.vcf").open() as f:
                rows = [line for line in f if not line.startswith("#")]
            assert len(rows) == (100 if task == "phasing" else 50)
        beagle.export(panel, "phasing", tmp_path)
        assert "ref=ref.vcf" in beagle.java_command(tmp_path, "phasing")

    def test_gp(self, panel, tmp_path):
        assert "gp=true" in beagle.java_command(tmp_path, "joint", gp=True)
        assert "gp=true" not in beagle.java_command(tmp_path, "joint")
        output = tmp_path / "joint-beagle.vcf.gz"
        with gzip.open(output, "wt") as f:
            print("#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT Q0 Q1", file=f)
            for j, h in enumerate(panel.truth):
                info = "." if panel.typed[j] else "IMP"
                calls = []
                for a, b in h.reshape(2, 2):
                    gp = ["0", "0", "0"]
                    gp[a + b] = "1"
                    calls.append(f"{a}|{b}:{a + b}:{','.join(gp)}")
                print(
                    2,
                    j + 1,
                    ".",
                    "A",
                    "C",
                    ".",
                    "PASS",
                    info,
                    "GT:DS:GP",
                    *calls,
                    file=f,
                )
        result = beagle.read(panel, "joint", tmp_path)
        assert result["gp"].shape == (100, 2, 3)
        np.testing.assert_array_equal(result["gp"].argmax(axis=2), result["dosage"])
