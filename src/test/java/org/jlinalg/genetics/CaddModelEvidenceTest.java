/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.*;
import java.nio.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class CaddModelEvidenceTest {
    static CaddLinearScoring model() { return new CaddLinearScoring(new double[]{1, -2}, new double[]{2, 4}, 0.5); }
    static byte[] floats(float... values) { var b = ByteBuffer.allocate(values.length * 4).order(ByteOrder.LITTLE_ENDIAN); for (float v : values) b.putFloat(v); return b.array(); }
    static byte[] doubles(double... values) { var b = ByteBuffer.allocate(values.length * 8).order(ByteOrder.LITTLE_ENDIAN); for (double v : values) b.putDouble(v); return b.array(); }
    static ByteArrayInputStream stream(byte[] bytes) { return new ByteArrayInputStream(bytes); }
    static CaddModelEvidence.Statistics audit(byte[] input, byte[] scaled, byte[] raw, long rows) throws IOException {
        return CaddModelEvidence.audit(model(), stream(input), stream(scaled), stream(raw), rows,
                new CaddModelEvidence.Limits(100, 200, 2), (ordinal, source, prediction) -> { });
    }
    @Test void checksEveryLiteralScaledBitAndDecisionInOrder() throws Exception {
        var observed = new ArrayList<Double>();
        var stats = CaddModelEvidence.audit(model(), stream(floats(-0.0f, 8, 2, 4)), stream(floats(-0.0f, 2, 1, 1)), stream(doubles(-3.5, -0.5)), 2,
                new CaddModelEvidence.Limits(2, 4, 2), (ordinal, source, prediction) -> { assertEquals(observed.size() + 1L, ordinal); observed.add(source); });
        assertEquals(List.of(-3.5, -0.5), observed); assertEquals(2, stats.rows()); assertEquals(4, stats.featureValues()); assertEquals(2, stats.exactRawBitRows()); assertEquals(0, stats.boundedDifferentRawBitRows());
    }
    @Test void retainsBoundedRawDifferencesRatherThanClaimingBitEquality() throws Exception {
        double source = Math.nextUp(-3.5);
        var stats = audit(floats(0, 8), floats(0, 2), doubles(source), 1);
        assertEquals(1, stats.boundedDifferentRawBitRows()); assertEquals(0, stats.exactRawBitRows()); assertEquals(Math.abs(source + 3.5), stats.maximumAbsoluteRawDifference()); assertTrue(stats.maximumNumericalEnvelope() >= stats.maximumAbsoluteRawDifference());
    }
    @Test void signedZeroScalingDifferencesAreNotNormalized() {
        var failure = assertThrows(IOException.class, () -> audit(floats(-0.0f, 8), floats(+0.0f, 2), doubles(-3.5), 1));
        assertTrue(failure.getMessage().contains("row 1, feature 1"));
    }
    @Test void incompleteAndExtraBytesFailForEverySourceStream() {
        byte[][] good = {floats(0, 8), floats(0, 2), doubles(-3.5)};
        for (int selected = 0; selected < 3; selected++) {
            byte[][] shortCase = good.clone(), longCase = good.clone();
            shortCase[selected] = Arrays.copyOf(good[selected], good[selected].length - 1);
            longCase[selected] = Arrays.copyOf(good[selected], good[selected].length + 1);
            assertThrows(IOException.class, () -> audit(shortCase[0], shortCase[1], shortCase[2], 1));
            assertThrows(IOException.class, () -> audit(longCase[0], longCase[1], longCase[2], 1));
        }
    }
    @Test void nonfiniteOrOutOfEnvelopeRawScoresAdmitNoAudit() {
        for (double source : new double[]{Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, 100})
            assertThrows(IOException.class, () -> audit(floats(0, 8), floats(0, 2), doubles(source), 1));
    }
    @Test void nonfiniteInputsAreNotFilledOrDropped() {
        for (float input : new float[]{Float.NaN, Float.POSITIVE_INFINITY, Float.NEGATIVE_INFINITY})
            assertThrows(IOException.class, () -> audit(floats(input, 8), floats(0, 2), doubles(-3.5), 1));
    }
    @Test void capacityIsCheckedBeforeReadingAndEmptyEvidenceIsExplicit() throws Exception {
        var input = stream(floats(0, 8));
        assertThrows(IOException.class, () -> CaddModelEvidence.audit(model(), input, stream(floats(0, 2)), stream(doubles(-3.5)), 1,
                new CaddModelEvidence.Limits(1, 1, 2), (ordinal, source, prediction) -> fail("No row should be admitted")));
        assertEquals(8, input.available()); assertEquals(0, audit(new byte[0], new byte[0], new byte[0], 0).rows());
        assertThrows(IOException.class, () -> audit(floats(0), new byte[0], new byte[0], 0));
    }
    @Test void callbackFailuresArePreservedAndCallerStreamsRemainOpen() {
        class Owned extends ByteArrayInputStream { boolean closed; Owned(byte[] raw) { super(raw); } public void close() { closed = true; } }
        var input = new Owned(floats(0, 8)); var scaled = new Owned(floats(0, 2)); var raw = new Owned(doubles(-3.5));
        IOException expected = new IOException("Downstream source-token mismatch");
        assertSame(expected, assertThrows(IOException.class, () -> CaddModelEvidence.audit(model(), input, scaled, raw, 1,
                new CaddModelEvidence.Limits(1, 2, 2), (ordinal, source, prediction) -> { throw expected; })));
        assertFalse(input.closed); assertFalse(scaled.closed); assertFalse(raw.closed);
    }
}
