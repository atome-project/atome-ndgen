#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
"""Generate synthetic ENDF-6 fixture files for atome-ndgen tests."""

import os

FIXTURE_DIR = os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "..", "test", "fixtures"
)


def fmt_float(v, width=11):
    """Format a float in ENDF-6 style: 11 chars, right-justified."""
    if v == 0.0:
        return " " * width
    s = f"{v:.6E}"
    if "E" in s:
        mantissa, exp = s.split("E")
        exp_int = int(exp)
        sign = "+" if exp_int >= 0 else "-"
        s = f"{mantissa}{sign}{abs(exp_int):02d}"
    return s.rjust(width)


def fmt_int(v, width=11):
    """Format an int in ENDF-6 style: right-justified, blank if zero."""
    if v == 0:
        return " " * width
    return str(v).rjust(width)


def make_card(fields, mat, mf, mt, seq):
    """Build an 80-column ENDF-6 card from 6 field strings + MAT/MF/MT/seq."""
    line = "".join(f.ljust(11)[:11] for f in fields)
    line += str(mat).rjust(4) + str(mf).rjust(2) + str(mt).rjust(3) + str(seq).rjust(5)
    return line.ljust(80)


def cont_card(c1, c2, l1, l2, n1, n2, mat, mf, mt, seq):
    """Build a CONT header card."""
    fields = [
        fmt_float(c1), fmt_float(c2),
        fmt_int(l1), fmt_int(l2),
        fmt_int(n1), fmt_int(n2),
    ]
    return make_card(fields, mat, mf, mt, seq)


def int_data_card(ints, mat, mf, mt, seq):
    """Build a data card with integer fields (for interpolation tables)."""
    fields = [fmt_int(v) for v in ints] + [" " * 11] * (6 - len(ints))
    return make_card(fields[:6], mat, mf, mt, seq)


def float_data_card(floats, mat, mf, mt, seq):
    """Build a data card with float fields (for x,y data)."""
    fields = [fmt_float(v) for v in floats] + [" " * 11] * (6 - len(floats))
    return make_card(fields[:6], mat, mf, mt, seq)


def write_fixture(name, lines):
    path = os.path.join(FIXTURE_DIR, name)
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"Wrote {path} ({len(lines)} lines)")


# === MF=3 fixture: simple elastic scattering cross section ===
def make_mf3_fixture():
    lines = []
    seq = 1
    mat = 9228
    # HEAD: (ZA=92238, AWR=237.0, 0, 0, 0, 0) MF=3, MT=2
    lines.append(cont_card(92238.0, 237.0, 0, 0, 0, 0, mat, 3, 2, seq)); seq += 1
    # TAB1 header: (QM=0.0, QI=0.0, 0, LR=0, NR=1, NP=4)
    lines.append(cont_card(0.0, 0.0, 0, 0, 1, 4, mat, 3, 2, seq)); seq += 1
    # Interp table: (NBT=4, INT=2) in fields 1,2
    lines.append(int_data_card([4, 2], mat, 3, 2, seq)); seq += 1
    # Data: (1.0,10.0), (10.0,8.0), (100.0,5.0) on card 1
    lines.append(float_data_card([1.0, 10.0, 10.0, 8.0, 100.0, 5.0], mat, 3, 2, seq)); seq += 1
    # Data: (1000.0,3.0) on card 2
    lines.append(float_data_card([1000.0, 3.0], mat, 3, 2, seq)); seq += 1
    # SEND
    lines.append(cont_card(0, 0, 0, 0, 0, 0, mat, 0, 0, seq))
    return lines


# === MF=2/MT=151 fixture: single s-wave resonance ===
def make_mf2_fixture():
    lines = []
    seq = 1
    mat = 9228
    # HEAD: (ZA=92238, AWR=237.0, 0, 0, NIS=1, 0)
    lines.append(cont_card(92238.0, 237.0, 0, 0, 1, 0, mat, 2, 151, seq)); seq += 1
    # Isotope CONT: (ZAI=92238.0, ABN=1.0, 0, LFW=0, NER=1, 0)
    # NER is in N1 (field 5), not N2 (field 6), per ENDF-6 §2.1
    lines.append(cont_card(92238.0, 1.0, 0, 0, 1, 0, mat, 2, 151, seq)); seq += 1
    # Range CONT: (EL=1.0, EH=1000.0, LRU=1, LRF=1, NRO=0, NAPS=0)
    lines.append(cont_card(1.0, 1000.0, 1, 1, 0, 0, mat, 2, 151, seq)); seq += 1
    # L-state CONT: (SPI=0.0, AP=0.0, 0, 0, NLS=1, 0)
    lines.append(cont_card(0.0, 0.0, 0, 0, 1, 0, mat, 2, 151, seq)); seq += 1
    # L-wave LIST header: (AWRI=237.0, QX=0.0, L=0, LRX=0, 6*NRS=6, NRS=1)
    lines.append(cont_card(237.0, 0.0, 0, 0, 6, 1, mat, 2, 151, seq)); seq += 1
    # L-wave data: (ER=100.0, AJ=0.5, GT=0.03, GN=0.01, GG=0.02, GF=0.0)
    lines.append(float_data_card([100.0, 0.5, 0.03, 0.01, 0.02, 0.0], mat, 2, 151, seq)); seq += 1
    # SEND
    lines.append(cont_card(0, 0, 0, 0, 0, 0, mat, 0, 0, seq))
    return lines


# === TAB2 fixture: 2D table with 2 child TAB1s ===
def make_tab2_fixture():
    lines = []
    seq = 1
    mat = 1
    # TAB2 header: (C1=0.0, C2=0.0, L1=0, L2=0, NR=1, NZ=2)
    lines.append(cont_card(0.0, 0.0, 0, 0, 1, 2, mat, 3, 2, seq)); seq += 1
    # Interp regions for z: (NBT=2, INT=2)
    lines.append(int_data_card([2, 2], mat, 3, 2, seq)); seq += 1
    # Child TAB1 #1 header: (C1=0, C2=z1=300.0, 0, LR=0, NR=1, NP=2)
    # ENDF-6 TAB2: z_i is carried in each child TAB1's C2 field.
    lines.append(cont_card(0.0, 300.0, 0, 0, 1, 2, mat, 3, 2, seq)); seq += 1
    # Child TAB1 #1 interp: (NBT=2, INT=2)
    lines.append(int_data_card([2, 2], mat, 3, 2, seq)); seq += 1
    # Child TAB1 #1 data: (1.0, 10.0), (100.0, 20.0)
    lines.append(float_data_card([1.0, 10.0, 100.0, 20.0], mat, 3, 2, seq)); seq += 1
    # Child TAB1 #2 header: (C1=0, C2=z2=600.0, 0, LR=0, NR=1, NP=2)
    lines.append(cont_card(0.0, 600.0, 0, 0, 1, 2, mat, 3, 2, seq)); seq += 1
    # Child TAB1 #2 interp: (NBT=2, INT=2)
    lines.append(int_data_card([2, 2], mat, 3, 2, seq)); seq += 1
    # Child TAB1 #2 data: (1.0, 20.0), (100.0, 40.0)
    lines.append(float_data_card([1.0, 20.0, 100.0, 40.0], mat, 3, 2, seq)); seq += 1
    # SEND
    lines.append(cont_card(0, 0, 0, 0, 0, 0, mat, 0, 0, seq))
    return lines


# === MF=2/MT=151 MLBW fixture: two s-wave resonances same J ===
def make_mf2_mlbw_fixture():
    lines = []
    seq = 1
    mat = 9228
    # HEAD: (ZA=92238, AWR=237.0, 0, 0, NIS=1, 0)
    lines.append(cont_card(92238.0, 237.0, 0, 0, 1, 0, mat, 2, 151, seq)); seq += 1
    # Isotope CONT: (ZAI=92238.0, ABN=1.0, 0, LFW=0, NER=1, 0)
    lines.append(cont_card(92238.0, 1.0, 0, 0, 1, 0, mat, 2, 151, seq)); seq += 1
    # Range CONT: (EL=1.0, EH=100.0, LRU=1, LRF=2, NRO=0, NAPS=0)
    lines.append(cont_card(1.0, 100.0, 1, 2, 0, 0, mat, 2, 151, seq)); seq += 1
    # L-state CONT: (SPI=0.0, AP=0.94, 0, 0, NLS=1, 0)
    lines.append(cont_card(0.0, 0.94, 0, 0, 1, 0, mat, 2, 151, seq)); seq += 1
    # L-wave LIST header: (AWRI=237.0, QX=0.0, L=0, LRX=0, 6*NRS=12, NRS=2)
    lines.append(cont_card(237.0, 0.0, 0, 0, 12, 2, mat, 2, 151, seq)); seq += 1
    # Resonance 1: (ER=6.67, AJ=0.5, GT=0.0245, GN=0.0015, GG=0.023, GF=0.0)
    lines.append(float_data_card([6.67, 0.5, 0.0245, 0.0015, 0.023, 0.0], mat, 2, 151, seq)); seq += 1
    # Resonance 2: (ER=20.87, AJ=0.5, GT=0.033, GN=0.0102, GG=0.0228, GF=0.0)
    lines.append(float_data_card([20.87, 0.5, 0.033, 0.0102, 0.0228, 0.0], mat, 2, 151, seq)); seq += 1
    # SEND
    lines.append(cont_card(0, 0, 0, 0, 0, 0, mat, 0, 0, seq))
    return lines


# === MF=3 multi-section fixture: elastic (MT=2), capture (MT=102), threshold (MT=4) ===
def make_mf3_multi_fixture():
    lines = []
    seq = 1
    mat = 9228
    # MT=2 elastic on [1, 1000]
    lines.append(cont_card(92238.0, 237.0, 0, 0, 0, 0, mat, 3, 2, seq)); seq += 1
    lines.append(cont_card(0.0, 0.0, 0, 0, 1, 2, mat, 3, 2, seq)); seq += 1
    lines.append(int_data_card([2, 2], mat, 3, 2, seq)); seq += 1
    lines.append(float_data_card([1.0, 0.5, 1000.0, 0.5], mat, 3, 2, seq)); seq += 1
    lines.append(cont_card(0, 0, 0, 0, 0, 0, mat, 3, 0, seq)); seq += 1
    # MT=102 capture on [1, 1000]
    lines.append(cont_card(92238.0, 237.0, 0, 0, 0, 0, mat, 3, 102, seq)); seq += 1
    lines.append(cont_card(0.0, 0.0, 0, 0, 1, 2, mat, 3, 102, seq)); seq += 1
    lines.append(int_data_card([2, 2], mat, 3, 102, seq)); seq += 1
    lines.append(float_data_card([1.0, 0.2, 1000.0, 0.05], mat, 3, 102, seq)); seq += 1
    lines.append(cont_card(0, 0, 0, 0, 0, 0, mat, 3, 0, seq)); seq += 1
    # MT=4 threshold inelastic on [100, 1000]
    lines.append(cont_card(92238.0, 237.0, 0, 0, 0, 0, mat, 3, 4, seq)); seq += 1
    lines.append(cont_card(0.0, -45000.0, 0, 0, 1, 2, mat, 3, 4, seq)); seq += 1
    lines.append(int_data_card([2, 2], mat, 3, 4, seq)); seq += 1
    lines.append(float_data_card([100.0, 0.0, 1000.0, 1.5], mat, 3, 4, seq)); seq += 1
    lines.append(cont_card(0, 0, 0, 0, 0, 0, mat, 0, 0, seq))
    return lines


# === MF=2/MT=151 Reich-Moore (LRF=3) fixture: two fissile s-wave resonances ===
def make_mf2_rm_fixture():
    lines = []
    seq = 1
    mat = 9437
    # HEAD: (ZA=94239, AWR=237.0, 0, 0, NIS=1, 0)
    lines.append(cont_card(94239.0, 237.0, 0, 0, 1, 0, mat, 2, 151, seq)); seq += 1
    # Isotope CONT: (ZAI=94239.0, ABN=1.0, 0, LFW=0, NER=1, 0)
    lines.append(cont_card(94239.0, 1.0, 0, 0, 1, 0, mat, 2, 151, seq)); seq += 1
    # Range CONT: (EL=0.01, EH=100.0, LRU=1, LRF=3, NRO=0, NAPS=0)
    lines.append(cont_card(0.01, 100.0, 1, 3, 0, 0, mat, 2, 151, seq)); seq += 1
    # Spin CONT: (SPI=0.5, AP=0.95, 0, 0, NLS=1, 0)
    lines.append(cont_card(0.5, 0.95, 0, 0, 1, 0, mat, 2, 151, seq)); seq += 1
    # l-wave LIST: (AWRI=237.0, APL=0.95, L=0, 0, 12, 2)
    lines.append(cont_card(237.0, 0.95, 0, 0, 12, 2, mat, 2, 151, seq)); seq += 1
    # (ER, AJ, GN, GG, GFA, GFB)
    lines.append(float_data_card([7.83, 1.0, 0.0008, 0.04, 0.03, -0.01], mat, 2, 151, seq)); seq += 1
    lines.append(float_data_card([11.89, 1.0, 0.0011, 0.04, 0.02, 0.015], mat, 2, 151, seq)); seq += 1
    lines.append(cont_card(0, 0, 0, 0, 0, 0, mat, 0, 0, seq))
    return lines


# === MF=2/MT=151 RML (LRF=7, KRM=3) fixture: single s-wave capture+elastic ===
def make_mf2_rml_fixture():
    lines = []
    seq = 1
    mat = 9228
    lines.append(cont_card(92238.0, 237.0, 0, 0, 1, 0, mat, 2, 151, seq)); seq += 1
    lines.append(cont_card(92238.0, 1.0, 0, 0, 1, 0, mat, 2, 151, seq)); seq += 1
    # Range: (EL=1.0, EH=100.0, LRU=1, LRF=7, NRO=0, NAPS=0)
    lines.append(cont_card(1.0, 100.0, 1, 7, 0, 0, mat, 2, 151, seq)); seq += 1
    # Control CONT: (0, 0, IFG=1, KRM=3, NJS=1, KRL=0)
    lines.append(cont_card(0.0, 0.0, 1, 3, 1, 0, mat, 2, 151, seq)); seq += 1
    # Particle pairs LIST: NPP=2 -> 24 floats (capture MT=102, elastic MT=2)
    lines.append(cont_card(0.0, 0.0, 2, 0, 24, 4, mat, 2, 151, seq)); seq += 1
    lines.append(float_data_card([0.0, 238.0, 0.0, 92.0, 1.0, 0.0], mat, 2, 151, seq)); seq += 1
    lines.append(float_data_card([0.0, 0.0, 0.0, 102.0, 0.0, 0.0], mat, 2, 151, seq)); seq += 1
    lines.append(float_data_card([1.0, 237.0, 0.0, 92.0, 0.5, 0.0], mat, 2, 151, seq)); seq += 1
    lines.append(float_data_card([0.0, 1.0, 0.0, 2.0, 0.0, 0.0], mat, 2, 151, seq)); seq += 1
    # Spin group 1 channel LIST: (AJ=0.5, PJ=1.0, KBK=0, KPS=0, 12, NCH=2)
    lines.append(cont_card(0.5, 1.0, 0, 0, 12, 2, mat, 2, 151, seq)); seq += 1
    lines.append(float_data_card([1.0, 0.0, 0.0, 0.0, 0.94, 0.94], mat, 2, 151, seq)); seq += 1
    lines.append(float_data_card([2.0, 0.0, 0.0, 0.0, 0.94, 0.94], mat, 2, 151, seq)); seq += 1
    # Resonance LIST: (0, 0, 0, NRS=1, NPL=6, NRS=1) stride=6
    lines.append(cont_card(0.0, 0.0, 0, 1, 6, 1, mat, 2, 151, seq)); seq += 1
    lines.append(float_data_card([6.67, 0.023, 0.0015, 0.0, 0.0, 0.0], mat, 2, 151, seq)); seq += 1
    lines.append(cont_card(0, 0, 0, 0, 0, 0, mat, 0, 0, seq))
    return lines


if __name__ == "__main__":
    os.makedirs(FIXTURE_DIR, exist_ok=True)
    write_fixture("mf3_elastic.endf", make_mf3_fixture())
    write_fixture("mf2_slbw_single.endf", make_mf2_fixture())
    write_fixture("tab2_two_child.endf", make_tab2_fixture())
    write_fixture("mf2_mlbw_two.endf", make_mf2_mlbw_fixture())
    write_fixture("mf3_multi.endf", make_mf3_multi_fixture())
    write_fixture("mf2_rm_two.endf", make_mf2_rm_fixture())
    write_fixture("mf2_rml_single.endf", make_mf2_rml_fixture())
