/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.spatial;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;

/** Tangram 1.0.3 project_cell_annotations for dense floating-point cell-by-spot mappings. */
public final class TangramProjection {
    private final List<String> columns = new ArrayList<>();
    private final int[] cellColumn;
    private final double[][] scores;
    private int cellsRead;

    public TangramProjection(Object[] labels, int spots) {
        var assignments = new LinkedHashMap<Object, Integer>();
        boolean overwritten = false;
        for (Object raw : labels) {
            Object label = category(raw);
            if (assignments.containsKey(label)) continue;
            if ("cl".equals(label)) {
                // This literal overwrites the upstream one-hot encoder's temporary string column.
                overwritten = true;
                assignments.put(label, -1);
            } else {
                int index = columns.size();
                columns.add(display(label));
                // A missing categorical label compares unequal to itself in pandas.
                assignments.put(label, label == null || overwritten ? -1 : index);
            }
        }
        cellColumn = new int[labels.length];
        for (int i = 0; i < labels.length; i++) cellColumn[i] = assignments.get(category(labels[i]));
        scores = new double[spots][columns.size()];
    }

    private static Object category(Object value) {
        if (value instanceof Number n && Double.isNaN(n.doubleValue())) return null;
        if (value instanceof Double d && d == 0) return 0.0;
        if (value instanceof Float f && f == 0) return 0.0f;
        return value;
    }

    private static String display(Object label) {
        if (label == null) return "";
        if (label instanceof Boolean bit) return bit ? "True" : "False";
        return label.toString();
    }

    public List<String> columns() { return List.copyOf(columns); }

    /** Each flat block contains contiguous mapping rows in their original cell order. */
    public void addBlock(Object values, int rows) {
        if (rows < 0 || rows > cellColumn.length - cellsRead)
            throw new IllegalArgumentException("Mapping block extends beyond its observation axis.");
        int length = Math.multiplyExact(rows, scores.length);
        if (values instanceof float[] f && f.length == length) {
            for (int i = 0; i < rows; i++)
                for (int j = 0; j < scores.length; j++)
                    add(scores[j], cellColumn[cellsRead + i], f[i * scores.length + j]);
        } else if (values instanceof double[] d && d.length == length) {
            for (int i = 0; i < rows; i++)
                for (int j = 0; j < scores.length; j++)
                    add(scores[j], cellColumn[cellsRead + i], d[i * scores.length + j]);
        } else throw new IllegalArgumentException("Expected a rectangular block of float32 or float64 mapping weights.");
        cellsRead += rows;
    }

    private static void add(double[] spot, int category, double weight) {
        if (Double.isFinite(weight)) {
            if (category >= 0) spot[category] += weight;
        } else {
            // In the dense product a nonfinite weight also multiplies every zero indicator.
            for (int i = 0; i < spot.length; i++) spot[i] += weight * (i == category ? 1.0 : 0.0);
        }
    }

    public double[][] scores() {
        if (cellsRead != cellColumn.length) throw new IllegalStateException("Incomplete mapping matrix.");
        return scores;
    }
}
