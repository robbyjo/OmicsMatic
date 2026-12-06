/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.concurrent.TimeUnit;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class NfcoreResampleWindowTest {
    @Test void firstInconclusiveSampleGetsAFullBoundedConfirmationWindow() {
        var window = new NfcoreProcess.ResampleWindow(25);
        // The first proc read and evidence write can already have taken longer than one polling interval.
        long firstRefusal = TimeUnit.SECONDS.toNanos(2);
        assertTrue(window.another(firstRefusal));
        assertTrue(window.another(firstRefusal + TimeUnit.MILLISECONDS.toNanos(24)));
        assertFalse(window.another(firstRefusal + TimeUnit.MILLISECONDS.toNanos(25)));
        assertFalse(window.another(firstRefusal + TimeUnit.SECONDS.toNanos(1)));
    }
}
