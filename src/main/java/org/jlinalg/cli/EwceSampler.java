/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.mrpresso.MrPressoRandom;

/** Reuses one permutation buffer for R's non-hash sample.int without replacement. */
final class EwceSampler {
    private final MrPressoRandom random;
    private final int[] members;
    private final int[] swaps;

    EwceSampler(int seed, int population, int sampleSize) {
        if (population > 10_000_000)
            throw new IllegalArgumentException("This seeded sampler supports the R non-hash branch up to ten million genes");
        random = new MrPressoRandom(seed, MrPressoRandom.Sampling.REJECTION);
        members = new int[population];
        swaps = new int[sampleSize];
        for (int i = 0; i < population; i++) members[i] = i;
    }

    void draw(int[] result) {
        for (int k = 0; k < result.length; k++) {
            int last = members.length - 1 - k;
            int picked = random.sampleIndex(last + 1);
            result[k] = members[picked];
            swap(picked, last);
            swaps[k] = picked;
        }
        for (int k = result.length - 1; k >= 0; k--) swap(swaps[k], members.length - 1 - k);
    }

    private void swap(int a, int b) {
        int temp = members[a];
        members[a] = members[b];
        members[b] = temp;
    }
}
