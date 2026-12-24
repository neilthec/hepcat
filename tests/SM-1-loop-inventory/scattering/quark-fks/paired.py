#!/usr/bin/env python3
"""Native mixed MadFKS for weak-partner and identical same-charge quarks."""
from paired_channels import channels
from rates import execute

TASKS = list(channels())


if __name__ == '__main__':
    execute(TASKS,857013,__doc__)
