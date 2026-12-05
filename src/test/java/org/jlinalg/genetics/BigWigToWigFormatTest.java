/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.assertEquals;

class BigWigToWigFormatTest {
    @Test void matchesCPrintfGeneralFormatIncludingExactHalfEvenTies() {
        assertEquals("1", BigWigToWig.format(1f));
        assertEquals("-0", BigWigToWig.format(-0.0f));
        assertEquals("1e+06", BigWigToWig.format(999999.5f));
        assertEquals("1.23456e+06", BigWigToWig.format(1234565f));
        assertEquals("1.23458e+06", BigWigToWig.format(1234575f));
        assertEquals("0.0001", BigWigToWig.format(.0001f));
        assertEquals("1e-05", BigWigToWig.format(.00001f));
        assertEquals("1.4013e-45", BigWigToWig.format(Float.MIN_VALUE));
        assertEquals("3.40282e+38", BigWigToWig.format(Float.MAX_VALUE));
        assertEquals("-inf", BigWigToWig.format(Float.NEGATIVE_INFINITY));
        assertEquals("nan", BigWigToWig.format(Float.NaN));
        assertEquals("-nan", BigWigToWig.format(Float.intBitsToFloat(0xffc00001)));
    }
}
