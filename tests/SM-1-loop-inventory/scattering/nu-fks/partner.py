#!/usr/bin/env python3
"""Native MG5_aMC neutral and charged interference for a single lepton doublet."""
from partner_channels import channels
from partner_ct import shift
from transfer import execute

TASKS = [(legs,'QED') for legs in channels()]


if __name__=='__main__':
    execute(TASKS, channels, shift, 725801, __doc__)
