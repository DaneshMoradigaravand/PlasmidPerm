"""The desktop application's HTTP API.

These run the real models through the real endpoints, because the point of the
API is that the window and the command line agree; a mocked predictor would
pass while the interface showed nothing.
"""

from __future__ import annotations

import json

import pytest

fastapi = pytest.importorskip("fastapi")
from fastapi.testclient import TestClient  # noqa: E402

from plasmidperm.server.app import MAX_SEQUENCES, create_app  # noqa: E402

GOOD = (
    "TGGGGAATATTGGACAATGGGCGCAAGCCTGATCCAGCAATGCCGCGTGTGTGAAGAAGGCCTTCGGGTTGTAAAGCACT"
    "TTTGTCCGGAAAGAAAACGCCGTGGTTAATACCCGTGGCGGATGACGGTACCGGAAGAATAAGCACCGGCTAACTACGTG"
    "CCAGCAGCCGCGGTAATACGTAGGGTGCGAGCGTTAATCGGAATTACTGGGCGTAAAGCGTGCGCAGGCGGTTTTGTAAG"
    "ACAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATTTGTGACTGCAAGGCTAGAGTGTGTCAGAGGGGGGTAGAAT"
    "TCCACGTGTAGCAGTGAAATGCGTAGAGATGTGGAGGAATACCGATGGCGAAGGCAGCCCCCTGGGATAACACTGACGTT"
    "CATGCACGAAAGCGTGGGGAGCAAACAGG"
)


@pytest.fixture(scope="module")
def client():
    return TestClient(create_app())


def test_status_lists_what_the_interface_needs(client):
    payload = client.get("/api/status").json()
    assert payload["plasmids"] == ["pB10", "pKJK5", "RP4"]
    assert "Order" in payload["ranks"]
    assert payload["models_ready"] is True
    assert payload["max_sequences"] == MAX_SEQUENCES


def test_index_and_assets_are_served(client):
    page = client.get("/")
    assert page.status_code == 200
    assert "PlasmidPerm" in page.text
    for asset in ("/static/app.js", "/static/styles.css", "/static/icon.svg"):
        assert client.get(asset).status_code == 200


def test_the_page_pulls_in_nothing_from_the_network(client):
    """The bundle has to work offline, so no CDN may creep into the page."""
    page = client.get("/").text
    assert "http://" not in page.replace("http://www.w3.org", "")
    assert "https://" not in page


def test_predict_from_pasted_fasta(client):
    response = client.post(
        "/api/predict",
        data={"text": f">seq1\n{GOOD}\n", "plasmid": "pKJK5", "rank": "Family"},
    )
    assert response.status_code == 200, response.text
    payload = response.json()
    (row,) = payload["rows"]
    assert row["tag"] == "seq1"
    assert row["plasmid"] == "pKJK5"
    assert row["ci_low"] <= row["permissiveness"] <= row["ci_high"]
    assert 0.0 <= row["confidence"] <= 1.0
    assert row["closest_Family"]
    assert payload["qc"]["ok"] == 1
    assert len(payload["per_tree"]["pKJK5"]["seq1"]) == row["n_trees"]


def test_predict_from_an_uploaded_file(client, tmp_path):
    path = tmp_path / "input.fasta"
    path.write_text(f">a\n{GOOD}\n>b\n{GOOD}\n")
    with path.open("rb") as handle:
        response = client.post(
            "/api/predict",
            data={"plasmid": "all", "rank": "Order"},
            files={"files": ("input.fasta", handle, "text/plain")},
        )
    assert response.status_code == 200, response.text
    payload = response.json()
    assert payload["plasmids"] == ["pB10", "pKJK5", "RP4"]
    assert len(payload["rows"]) == 6
    assert {r["tag"] for r in payload["rows"]} == {"a", "b"}


def test_a_bare_sequence_is_accepted_without_a_header(client):
    response = client.post("/api/predict", data={"text": GOOD})
    assert response.status_code == 200, response.text
    assert response.json()["rows"][0]["tag"] == "pasted_1"


def test_duplicate_labels_across_inputs_are_made_unique(client, tmp_path):
    path = tmp_path / "dup.fasta"
    path.write_text(f">seq1\n{GOOD}\n")
    with path.open("rb") as handle:
        response = client.post(
            "/api/predict",
            data={"text": f">seq1\n{GOOD}\n"},
            files={"files": ("dup.fasta", handle, "text/plain")},
        )
    tags = [row["tag"] for row in response.json()["rows"]]
    assert len(set(tags)) == 2


def test_qc_only_reports_without_predicting(client):
    response = client.post("/api/qc", data={"text": ">short\nACGTACGTAC\n"})
    assert response.status_code == 200
    payload = response.json()
    assert payload["error"] == 1
    assert payload["rows"][0]["status"] == "error"
    assert payload["expected_length"][0] < payload["expected_length"][1]


def test_strict_drops_unusable_sequences(client):
    response = client.post(
        "/api/predict",
        data={"text": f">good\n{GOOD}\n>bad\nACGTACGTAC\n", "strict": "true"},
    )
    assert response.status_code == 200, response.text
    assert [row["tag"] for row in response.json()["rows"]] == ["good"]


def test_strict_with_nothing_usable_explains_itself(client):
    response = client.post(
        "/api/predict", data={"text": ">bad\nACGTACGTAC\n", "strict": "true"}
    )
    assert response.status_code == 400
    assert "checks" in response.json()["detail"]


def test_a_tree_is_built_when_asked_for(client):
    response = client.post(
        "/api/predict",
        data={"text": f">a\n{GOOD}\n>b\n{GOOD[:400]}\n>c\n{GOOD[100:]}\n", "tree": "true"},
    )
    newick = response.json()["newick"]
    assert newick.endswith(";")
    assert "a" in newick and "c" in newick


def test_empty_input_is_refused(client):
    response = client.post("/api/predict", data={"text": "   "})
    assert response.status_code == 400
    assert "No sequences" in response.json()["detail"]


@pytest.mark.parametrize(
    "data,message",
    [
        ({"text": ">a\nACGT", "plasmid": "pXYZ"}, "Unknown plasmid"),
        ({"text": ">a\nACGT", "rank": "Tribe"}, "Unknown rank"),
        ({"text": ">a\nACGT", "interval": "1.5"}, "between 0 and 1"),
    ],
)
def test_bad_options_are_refused(client, data, message):
    response = client.post("/api/predict", data=data)
    assert response.status_code == 400
    assert message in response.json()["detail"]


def test_the_html_report_round_trips(client):
    rows = client.post("/api/predict", data={"text": f">seq1\n{GOOD}\n"}).json()["rows"]
    response = client.post("/api/report", json={"rows": rows, "newick": None})
    assert response.status_code == 200
    assert "<html" in response.text.lower()
    assert "seq1" in response.text


def test_the_report_needs_rows(client):
    assert client.post("/api/report", json={"rows": []}).status_code == 400


def test_the_bundled_example_is_served(client):
    text = client.get("/api/example").text
    assert text.startswith(">")
    assert text.count(">") >= 5


def test_a_huge_batch_is_truncated_rather_than_refused(client, monkeypatch):
    import plasmidperm.server.app as module

    monkeypatch.setattr(module, "MAX_SEQUENCES", 2)
    response = client.post(
        "/api/predict", data={"text": f">a\n{GOOD}\n>b\n{GOOD}\n>c\n{GOOD}\n"}
    )
    payload = response.json()
    assert payload["truncated"] is True
    assert len(payload["rows"]) == 2


def test_an_oversized_upload_is_refused(client, monkeypatch):
    import plasmidperm.server.app as module

    monkeypatch.setattr(module, "MAX_UPLOAD_BYTES", 16)
    response = client.post(
        "/api/predict",
        files={"files": ("big.fasta", b">a\n" + b"ACGT" * 100, "text/plain")},
    )
    assert response.status_code == 413


def test_gzipped_uploads_are_read(client):
    import gzip

    blob = gzip.compress(f">gz\n{GOOD}\n".encode())
    response = client.post(
        "/api/predict",
        files={"files": ("input.fasta.gz", blob, "application/gzip")},
    )
    assert response.status_code == 200, response.text
    assert response.json()["rows"][0]["tag"] == "gz"


def test_a_file_that_is_not_gzip_is_reported_clearly(client):
    response = client.post(
        "/api/predict", files={"files": ("input.fasta.gz", b"not gzip", "application/gzip")}
    )
    assert response.status_code == 400
    assert "gzip" in response.json()["detail"]


def test_the_api_payload_is_json_serialisable(client):
    payload = client.post("/api/predict", data={"text": f">seq1\n{GOOD}\n"}).json()
    json.dumps(payload)  # would already have failed, but says why if it ever does
