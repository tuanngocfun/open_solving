"""CLI validation for the derived copy; does not run the full certificate."""
import contextlib
import io
import unittest
import certify_beta11_h3_all_minors as rep

class CliTests(unittest.TestCase):
    def test_explicit_output(self):
        self.assertEqual(rep.parse_cli(["--indices", "48,2", "--out-tsv", "custom.tsv"]), ([48,2], "custom.tsv"))
    def test_range(self):
        self.assertEqual(rep.parse_cli(["--range", "4", "5"]), ([4,5], None))
    def test_invalid(self):
        bad = [["--indices", s] for s in ("0", "49", "1,1", "", "1,", "a")]
        bad += [["--range", "4", "3"], ["--range", "0", "48"], ["--range", "1", "49"], ["--all", "--indices", "1"], ["--all", "--bogus"], ["--indices", "1", "--tsv", "--out-tsv", "a"]]
        for args in bad:
            with self.subTest(args=args), contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as cm:
                rep.parse_cli(args)
            self.assertEqual(cm.exception.code,2)
    def test_row32_factor_pin(self):
        n=316381867157812957904202121124682158428066468633
        a,b=179675444598409,1760852006599762566813775639147537
        self.assertEqual(a*b,n)
        self.assertEqual(rep.strip_and_factor(n,use_gnu_factor=False,use_ecm=False),({a,b},1))
    def test_factor_status(self):
        self.assertEqual(rep.factor_status(1,0),"UNFAC_REMAINING")
        self.assertEqual(rep.factor_status(0,218),"FACTOR_COMPLETE_LIVE")
        self.assertEqual(rep.factor_status(0,0),"FACTOR_COMPLETE_NO_REPORTED_LIVE")

if __name__=="__main__":
    unittest.main(verbosity=2)
