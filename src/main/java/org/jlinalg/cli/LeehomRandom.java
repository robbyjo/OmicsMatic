/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** Historical Linux libc rand stream used for disagreements between equally scored observations. */
final class LeehomRandom {
    private final int[] state = new int[31];
    private int front = 3, back;
    LeehomRandom(long seed) {
        if (seed < 0 || seed > 0xffff_ffffL) throw new IllegalArgumentException("--seed must be an unsigned 32-bit integer");
        int word = seed == 0 ? 1 : (int)seed;
        state[0] = word;
        for (int i=1; i<state.length; i++) {
            long next = 16807L*(word%127773) - 2836L*(word/127773);
            if (next<0) next += Integer.MAX_VALUE;
            word=(int)next;
            state[i]=word;
        }
        for (int i=0; i<310; i++) nextInt();
    }
    int nextInt() {
        int value=state[front]+state[back];
        state[front]=value;
        if (++front==state.length) front=0;
        if (++back==state.length) back=0;
        return value>>>1;
    }
}
