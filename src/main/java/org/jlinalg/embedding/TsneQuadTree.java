/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import java.util.Arrays;

/** A reusable 2-D center-of-mass tree for the Student-t repulsive forces. */
final class TsneQuadTree {
    private static final float DUPLICATE_TOLERANCE = 1e-6f;
    private static final class Cell {
        final Cell[] children = new Cell[4];
        float xLow, xHigh, yLow, yHigh, xMid, yMid, widthSquared, meanX, meanY;
        int count;
        boolean leaf;
    }

    private Cell[] pool = new Cell[128];
    private int used;
    private Cell root;
    private float forceX, forceY;
    private double normalization;

    private Cell cell(float xl, float xh, float yl, float yh, float x, float y, int count) {
        if (used == pool.length) pool = Arrays.copyOf(pool, 2 * used);
        Cell c = pool[used];
        if (c == null) pool[used] = c = new Cell();
        used++;
        Arrays.fill(c.children, null);
        c.xLow = xl; c.xHigh = xh; c.yLow = yl; c.yHigh = yh;
        c.xMid = (xl + xh) / 2; c.yMid = (yl + yh) / 2;
        float width = Math.max(xh - xl, yh - yl);
        c.widthSquared = width * width;
        if (!Float.isFinite(c.widthSquared) || !Float.isFinite(c.xMid) || !Float.isFinite(c.yMid))
            throw new ArithmeticException("t-SNE embedding exceeds the float32 tree range");
        c.meanX = x; c.meanY = y; c.count = count; c.leaf = true;
        return c;
    }

    void build(float[] positions) {
        float xl = positions[0], xh = xl, yl = positions[1], yh = yl;
        for (int i = 2; i < positions.length; i += 2) {
            xl = Math.min(xl, positions[i]); xh = Math.max(xh, positions[i]);
            yl = Math.min(yl, positions[i + 1]); yh = Math.max(yh, positions[i + 1]);
        }
        used = 0;
        root = cell(xl, upper(xh), yl, upper(yh), positions[0], positions[1], 1);
        for (int i = 2; i < positions.length; i += 2) insert(positions[i], positions[i + 1]);
    }

    private static float upper(float high) {
        return Math.max(high * (1 + 0.001f * Math.signum(high)), high + 0.001f);
    }

    private static int quadrant(Cell c, float x, float y) {
        return (x >= c.xMid ? 2 : 0) + (y >= c.yMid ? 1 : 0);
    }

    private void addChild(Cell parent, int q, float x, float y, int count) {
        boolean right = (q & 2) != 0, top = (q & 1) != 0;
        parent.children[q] = cell(right ? parent.xMid : parent.xLow, right ? parent.xHigh : parent.xMid,
                                  top ? parent.yMid : parent.yLow, top ? parent.yHigh : parent.yMid,
                                  x, y, count);
        parent.leaf = false;
    }

    private void insert(float x, float y) {
        Cell c = root;
        for (int depth = 0; depth < 256; depth++) {
            if (c.leaf) {
                if (Math.abs(x - c.meanX) <= DUPLICATE_TOLERANCE && Math.abs(y - c.meanY) <= DUPLICATE_TOLERANCE) {
                    c.count++;
                    return;
                }
                addChild(c, quadrant(c, c.meanX, c.meanY), c.meanX, c.meanY, c.count);
            }
            c.meanX = (c.count * c.meanX + x) / (c.count + 1);
            c.meanY = (c.count * c.meanY + y) / (c.count + 1);
            c.count++;
            int q = quadrant(c, x, y);
            if (c.children[q] == null) {
                addChild(c, q, x, y, 1);
                return;
            }
            c = c.children[q];
        }
        throw new ArithmeticException("Float32 tree could not separate embedding coordinates; rescale the initialization");
    }

    double repulsion(float[] positions, float angle, float[] forces) {
        build(positions);
        normalization = 0;
        float thetaSquared = angle * angle;
        for (int i = 0; i < positions.length; i += 2) {
            forceX = 0; forceY = 0;
            visit(root, positions[i], positions[i + 1], thetaSquared);
            forces[i] = forceX;
            forces[i + 1] = forceY;
        }
        return Math.max(normalization, Math.ulp(1.0));
    }

    private void visit(Cell c, float x, float y, float thetaSquared) {
        float dx = x - c.meanX, dy = y - c.meanY;
        if (c.leaf && Math.abs(dx) <= DUPLICATE_TOLERANCE && Math.abs(dy) <= DUPLICATE_TOLERANCE) return;
        float squared = dx * dx + dy * dy;
        if (c.leaf || c.widthSquared / squared < thetaSquared) {
            double q = 1f / (1f + squared);
            normalization += c.count * q;
            float weight = (float) (c.count * q * q);
            forceX += weight * dx;
            forceY += weight * dy;
            return;
        }
        for (Cell child : c.children) if (child != null) visit(child, x, y, thetaSquared);
    }
}
