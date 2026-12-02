import csv
import io
import json
import tempfile
import unittest
import zipfile
from pathlib import Path

from longevity import drugage


HEADERS = sorted(drugage.REQUIRED_COLUMNS | {"ITP", "dosage", "strain"})


def archive_for(rows, member="drugage.csv"):
    text = io.StringIO(newline="")
    writer = csv.DictWriter(text, fieldnames=HEADERS)
    writer.writeheader()
    writer.writerows(rows)
    data = io.BytesIO()
    with zipfile.ZipFile(data, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr(member, text.getvalue())
    return data.getvalue()


def record(**updates):
    row = dict(compound_name="Example", species="Mus musculus", gender="Male", pubmed_id="123", avg_lifespan_change_percent="10", avg_lifespan_significance="S", max_lifespan_change_percent="", max_lifespan_significance="NA", dosage="not for display", ITP="Yes")
    row.update(updates)
    return row


class DrugAgeTests(unittest.TestCase):
    def test_endpoint_significance_and_unique_studies(self):
        data = drugage.normalize_archive(archive_for([
            record(), record(avg_lifespan_change_percent="20", avg_lifespan_significance="NS"),
            record(pubmed_id="456", avg_lifespan_change_percent="-10"),
            record(avg_lifespan_change_percent="100", avg_lifespan_significance="ND"),
            record(avg_lifespan_change_percent="", max_lifespan_change_percent="4", max_lifespan_significance="S"),
        ]), fetched_at="fixed")
        compound = data["compounds"][0]
        self.assertEqual((compound["record_count"], compound["study_count"]), (5, 2))
        self.assertEqual([compound[f"{k}_count"] for k in ["positive", "null", "negative", "unknown"]], [2, 1, 1, 1])
        self.assertEqual(data["records"][-1]["endpoint_used_for_count"], "maximum")
        self.assertNotIn("dosage", json.dumps(data))
        self.assertNotIn("not for display", json.dumps(data))

    def test_missing_values_are_unknown_not_negative(self):
        data = drugage.normalize_archive(archive_for([record(avg_lifespan_change_percent="NaN", avg_lifespan_significance="S", pubmed_id="javascript:bad")]))
        self.assertEqual(data["records"][0]["direction"], "unknown")
        self.assertIsNone(data["records"][0]["pubmed_id"])

    def test_bad_zip_and_traversal_member_rejected(self):
        for blob in [b"not zip", archive_for([record()], "../../drugage.csv")]:
            with self.assertRaises(drugage.DrugAgeError):
                drugage.normalize_archive(blob)

    def test_schema_change_rejected(self):
        blob = io.BytesIO()
        with zipfile.ZipFile(blob, "w") as archive:
            archive.writestr("drugage.csv", "new,column\n1,2\n")
        with self.assertRaises(drugage.DrugAgeError):
            drugage.normalize_archive(blob.getvalue())

    def test_atomic_snapshot_and_query(self):
        data = drugage.normalize_archive(archive_for([record(), record(compound_name="Other", species="Drosophila melanogaster")]))
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "catalog.json"
            self.assertFalse(drugage.load_catalog(path)["available"])
            drugage.save_catalog(data, path)
            result = drugage.query_catalog("MUS MUSCULUS", path=path)
            self.assertEqual(result["total_matches"], 1)
            self.assertEqual(result["compounds"][0]["name"], "Example")
            self.assertNotIn("records", result)
            self.assertEqual(result["provenance"]["sha256"], data["provenance"]["sha256"])
            self.assertEqual(drugage.query_catalog("no match", path=path)["compounds"], [])


if __name__ == "__main__":
    unittest.main()
