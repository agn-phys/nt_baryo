"""
Tests for simplified_model.py functions.
"""

import pytest
import numpy as np

import simplified_model as sm


def test_gR():
    """Test relativistic degrees of freedom gR at late times."""
    # Values computed from Mathematica and known from literature
    # Late time value where gR ~ 106
    assert pytest.approx(sm.gR(np.log(10**4)), abs=1e-1) == 106.1


def test_dgR():
    """Test derivative of gR with respect to log(T)."""
    # Values computed from Mathematica
    assert pytest.approx(sm.dgR(5)) == 2.68527
    assert pytest.approx(sm.dgR(np.log(5)), abs=1e-5) == 1.39172
    assert pytest.approx(np.exp(-5) * sm.dgR(5), abs=1e-5) == 0.0180932


def test_gS():
    """Test entropy degrees of freedom gS at late times."""
    # Values computed from Mathematica and known from literature
    # Late time value where gS ~ 106
    assert pytest.approx(sm.gS(np.log(10**4)), abs=1e-1) == 106.2
    
def test_IBB():
    """Test IBB function at specific points."""
    # Values computed from Mathematica
    assert pytest.approx(sm.IBB(350), abs=1e-5) == 0.13734
    assert pytest.approx(sm.IBB(400), abs=1e-5) == 0.12015