/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Map;

/** One-based, inclusive VCFtools windows, indexed from zero at each chromosome. */
record VcftoolsWindows(int size, int step) {
    VcftoolsWindows {
        if (size < 1) throw new IllegalArgumentException("--window must be positive");
        if (step <= 0 || step > size) step = size;
    }

    static VcftoolsWindows fromOptions(Map<String, String> options) {
        FollowupSupport.required(options, "window");
        int size = FollowupSupport.integer(options, "window", 0, 1, Integer.MAX_VALUE);
        int step = FollowupSupport.integer(options, "step", size, Integer.MIN_VALUE, Integer.MAX_VALUE);
        return new VcftoolsWindows(size, step);
    }

    long firstIndex(int position) {
        return position <= size ? 0 : ((long) position - size + step - 1) / step;
    }

    long lastIndex(int position) {
        return (position - 1L) / step;
    }

    long start(long index) {
        return index * step + 1;
    }

    long end(long index) {
        return index * step + size;
    }
}
