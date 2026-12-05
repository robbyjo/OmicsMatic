/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.lang.reflect.Array;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Map;
import io.jhdf.HdfFile;
import io.jhdf.api.Attribute;
import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import io.jhdf.api.Node;

/** Reads just the indexed obs dataframe columns needed for aggregation. */
final class GsMapObs {
    static Map<String, String> read(Path file, String annotation) {
        try (HdfFile hdf = new HdfFile(file)) {
            if (!(hdf.getChild("obs") instanceof Group obs))
                throw new IllegalArgumentException("H5AD has no /obs dataframe group: " + file);
            Object[] ids = index(obs);
            Object[] labels = column(obs, annotation);
            if (ids.length != labels.length)
                throw new IllegalArgumentException("H5AD obs index and annotation lengths differ: " + file);
            Map<String, String> result = new HashMap<>();
            for (int i = 0; i < ids.length; i++)
                put(result, text(ids[i]), text(labels[i]));
            return result;
        }
    }

    static void put(Map<String, String> obs, String spot, String label) {
        if (obs.containsKey(spot))
            throw new IllegalArgumentException("Reindexing only valid with uniquely valued Index objects: " + spot);
        obs.put(spot, label);
    }

    static Object[] index(Group frame) {
        Attribute indexAttribute = frame.getAttribute("_index");
        String indexName = indexAttribute == null ? "_index" : scalarString(indexAttribute.getData());
        return column(frame, indexName);
    }

    static Object[] column(Group obs, String name) {
        Node node = obs.getChild(name);
        if (node instanceof Dataset ds) {
            Object[] values = vector(ds);
            if (obs.getChild("__categories") instanceof Group legacy && legacy.getChild(name) instanceof Dataset categories)
                return categorical(values, vector(categories));
            return values;
        }
        if (node instanceof Group group) {
            if (group.getChild("codes") instanceof Dataset codes && group.getChild("categories") instanceof Dataset categories)
                return categorical(vector(codes), vector(categories));
            if (group.getChild("values") instanceof Dataset data && group.getChild("mask") instanceof Dataset mask) {
                Object[] values = vector(data), missing = vector(mask);
                if (values.length != missing.length) throw new IllegalArgumentException("H5AD nullable column mask length differs.");
                for (int i = 0; i < values.length; i++)
                    if (Boolean.TRUE.equals(missing[i]) || missing[i] instanceof Number n && n.intValue() != 0)
                        values[i] = null;
                return values;
            }
        }
        throw new IllegalArgumentException("Missing or unsupported H5AD obs column: " + name);
    }

    private static Object[] vector(Dataset dataset) {
        if (dataset.getDimensions().length != 1)
            throw new IllegalArgumentException("Expected a one-dimensional obs column: " + dataset.getPath());
        Object data = dataset.getData();
        Object[] result = new Object[dataset.getDimensions()[0]];
        for (int i = 0; i < result.length; i++) result[i] = Array.get(data, i);
        return result;
    }

    private static Object[] categorical(Object[] codes, Object[] categories) {
        Object[] result = new Object[codes.length];
        for (int i = 0; i < codes.length; i++) {
            int code = ((Number) codes[i]).intValue();
            if (code < -1 || code >= categories.length)
                throw new IllegalArgumentException("H5AD categorical code outside category range: " + code);
            if (code >= 0) result[i] = categories[code];
        }
        return result;
    }

    private static String scalarString(Object value) {
        return value.getClass().isArray() ? Array.get(value, 0).toString() : value.toString();
    }

    private static String text(Object value) {
        if (value == null || value instanceof Number number && Double.isNaN(number.doubleValue())) return null;
        if (value instanceof Boolean b) return b ? "True" : "False";
        return value.toString();
    }

    private GsMapObs() {}
}
