import csv, tempfile, unittest
from pathlib import Path

import content_producer


class Table1GroupHeaderTest(unittest.TestCase):
    def test_group_columns_use_strata_level_labels_not_internal_prefix(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "table1_table1_data.csv"
            with source.open("w", newline="") as f:
                csv.writer(f).writerows([
                    ["variable", "level", "row_type", "var_type", "summary_stat", "n_groups", "test_name", "test_r_call",
                     "p_value", "p_adjusted", "p_adj_method", "smd", "smd_type", "missing_n", "missing_pct",
                     "missing_pct_weighted", "weighted", "notes", "grp_Other admission source", "grp_Operating room"],
                    ["age", "NA", "label", "continuous", "median_iqr", "2", "the Mann-Whitney U test", "stats::wilcox.test(x ~ group)",
                     "0.001", "NA", "NA", "NA", "NA", "0", "0", "NA", "FALSE", "", "64 (52, 75)", "66 (55, 76)"],
                ])
            target = root / "table1_table1.md"
            content_producer.render_table(root, "baseline-table", source, target, {"var_meta": {"age": {"label": "Age", "unit": "years"}}})
            header = next(csv.reader((root / "table1_table1.display.csv").open(encoding="utf-8")))
            self.assertIn("Other admission source", header)
            self.assertIn("Operating room", header)
            self.assertFalse(any(h.startswith("grp_") for h in header))


if __name__ == "__main__":
    unittest.main()
