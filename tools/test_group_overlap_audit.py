import tempfile
import unittest
from pathlib import Path
from group_overlap_audit import groups, count_overlaps

class GroupAuditTests(unittest.TestCase):
    def test_multiple_partitions(self):
        self.assertEqual(count_overlaps({"a":{"1","2"},"b":{"2"},"c":{"1"}}),
                         {("a","b"):1,("a","c"):1,("b","c"):0})
    def test_duplicates_and_whitespace(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/"data.csv"
            p.write_text("group\n a \na\nb\n",encoding="utf-8")
            self.assertEqual(groups(p,"group"),{"a","b"})
    def test_missing(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/"data.csv"
            p.write_text('group\n""\n',encoding="utf-8")
            with self.assertRaises(ValueError):
                groups(p,"group")

if __name__ == "__main__":
    unittest.main()
