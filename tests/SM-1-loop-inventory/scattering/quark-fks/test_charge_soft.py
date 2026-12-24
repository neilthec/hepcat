"""Ensure mixed-order consistency tests retain independent local projections."""
from pathlib import Path
import tempfile
import unittest

import charge_soft


class SoftCharge(unittest.TestCase):
    def test_mixed_born(self):
        base = """      subroutine sbornsoft(pp,xi_i_fks,y_ij_fks,wgt)
      double precision iden_comp
      softcontr=0d0
                  softcontr=softcontr+wgt*eik*iden_comp
      wgt=softcontr
      end
      subroutine eikonal_reduced()
      end
"""
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            src = root/'SubProcesses/fks_singular.f'
            src.parent.mkdir()
            src.write_text(base)
            charge_soft.patch(root)
            result = src.read_text()
            self.assertIn('real(ans_cnt(1,qed_pos),16)',result)
            self.assertIn('real(amp_split_cnt(:,1,qed_pos),16)',result)
            self.assertIn('qsum=qsum+qterm*eik',result)
            self.assertIn('softcontr=softcontr+wgt*eik*iden_comp',result)
            self.assertNotIn('sum(amp_split',result)
            for line in result.splitlines():
                if not line.startswith('c'):
                    self.assertLessEqual(len(line),72)
            with self.assertRaises(ValueError):
                charge_soft.patch(root)
            src.write_text(base.replace('wgt*eik','wgt/eik'))
            with self.assertRaises(ValueError):
                charge_soft.patch(root)


if __name__=='__main__':
    unittest.main()
