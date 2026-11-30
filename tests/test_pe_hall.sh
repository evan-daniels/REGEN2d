#!/bin/sh
# test_pe_hall.sh -- electron-energy consistency of the Hall transport on manufactured fields (docs/pe_design.md 9.1):
# |A - B| converges at first order with the corrected enthalpy flux H_e J_n/n and does not with the old H_e J_n.
# The operators are the Python replicas in tools/pe_hall_consistency.py. Exit 0 = pass.
T=$(cd "$(dirname "$0")" && pwd)
exec python3 "$T/../tools/pe_hall_consistency.py" --mms
