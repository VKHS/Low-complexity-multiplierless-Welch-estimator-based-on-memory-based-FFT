import json

from mbwelch import emit, vectors


def test_generated_sources_up_to_date():
    assert emit.check() == []


def test_vectors_up_to_date():
    assert vectors.check() == []


def test_manifest_consistent():
    man = json.loads((vectors.VEC / "manifest.json").read_text())
    for name, e in man["sets"].items():
        assert e["n_out"] == 128 * e["groups"]
        assert all(v == 0 for v in e["saturations"].values())
        txt = (vectors.VEC / f"{name}_out.txt").read_text().split("\n")
        assert len([t for t in txt if t]) == e["n_out"]
