"""Enumerate all distinct beam assignments of the six vanishing families."""
from itertools import permutations
import unittest

from match_zero import null_orders
from inverse import channels, ZERO
from finite_order import CONJUGATE


def label(legs):
    return tuple(sorted(legs[:2])+sorted(legs[2:]))


class NullCrossings(unittest.TestCase):
    def test_external_orders(self):
        checks = null_orders()
        self.assertEqual(list(checks),list(range(49,63)))
        for i,row in enumerate(channels()):
            if row not in ZERO:
                continue
            a,b,c,d = row.split()
            all_in = [a,b,CONJUGATE[c],CONJUGATE[d]]
            possible = {label([x,y,CONJUGATE[z],CONJUGATE[w]])
                        for x,y,z,w in permutations(all_in)}
            scheduled = [label(legs) for key,legs in checks.values() if key==i]
            self.assertEqual(len(scheduled),len(possible)-1)
            self.assertEqual(set(scheduled),possible-{label(row.split())})


if __name__=="__main__":
    unittest.main()
