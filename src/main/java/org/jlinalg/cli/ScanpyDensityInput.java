/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import io.jhdf.api.Dataset;
import io.jhdf.api.Group;
import io.jhdf.api.Node;
import java.io.IOException;
import java.lang.reflect.Array;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Read only the selected two dimensions, identifiers and optional grouping column. */
record ScanpyDensityInput(String[] cells, double[] x, double[] y, int[] codes,
                          List<String> levels, String embedding, int first, int second) {
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();

    private static String label(Object value) throws IOException {
        if (value == null || value.toString().isBlank()
                || value.toString().chars().anyMatch(Character::isISOControl))
            throw new IOException("Use nonblank identifiers and categories without control characters");
        return value.toString();
    }

    private static String[] cells(Object[] values) throws IOException {
        var seen = new HashSet<String>();
        String[] names = new String[values.length];
        for (int i=0; i<names.length; i++) {
            names[i] = label(values[i]);
            if (!seen.add(names[i])) throw new IOException("Duplicate cell identifier at observation " + (i+1));
        }
        return names;
    }

    static int position(int component, String basis, int dimensions) throws IOException {
        long column = (long)component - (basis.equals("diffmap") ? 0 : 1);
        if (column < 0) column += dimensions;
        if (column < 0 || column >= dimensions)
            throw new IOException("Component " + component + " out of range for " + basis + " with "
                    + dimensions + " dimensions. Check --components");
        return (int)column;
    }

    static ScanpyDensityInput tsv(Path path, String basis, int[] pair, String groupby, Path categories)
            throws IOException {
        var levels = new LinkedHashMap<String,Integer>();
        if (groupby == null) levels.put("",0);
        if (categories != null) {
            try (var table = open(categories,TSV,"category")) {
                for (var row : table) {
                    String key = label(field(row,"category"));
                    if (levels.putIfAbsent(key,levels.size()) != null)
                        throw new IOException("Duplicate level in --categories");
                }
            }
        }
        try (var table = open(path,TSV,"cell")) {
            var columns = new ArrayList<>(table.getHeaderNames());
            columns.remove("cell");
            if (groupby != null && !columns.remove(groupby))
                throw new IOException("Supply a separate --groupby column in --coordinates");
            int a = position(pair[0],basis,columns.size()), b = position(pair[1],basis,columns.size());
            var ids = new ArrayList<String>();
            double[] x = new double[1024], y = new double[1024];
            int[] codes = new int[1024];
            for (var row : table) {
                int i = ids.size();
                if (i == x.length) {
                    x = Arrays.copyOf(x,Math.multiplyExact(2,i));
                    y = Arrays.copyOf(y,x.length);
                    codes = Arrays.copyOf(codes,x.length);
                }
                ids.add(field(row,"cell"));
                x[i] = number(field(row,columns.get(a)), "coordinate");
                y[i] = number(field(row,columns.get(b)), "coordinate");
                if (groupby == null) continue;
                String group = row.get(groupby);
                if (group.isEmpty()) codes[i] = -1;
                else {
                    label(group);
                    if (categories != null && !levels.containsKey(group))
                        throw new IOException("Unknown category at observation " + (i+1) + ". Check --categories");
                    codes[i] = levels.computeIfAbsent(group,k -> levels.size());
                }
            }
            int n = ids.size();
            return new ScanpyDensityInput(cells(ids.toArray()),Arrays.copyOf(x,n),Arrays.copyOf(y,n),
                    Arrays.copyOf(codes,n),List.copyOf(levels.keySet()),"coordinates",a,b);
        }
    }

    static ScanpyDensityInput h5ad(Path path, String basis, int[] pair, String groupby, boolean current)
            throws IOException {
        try (var hdf = new HdfFile(path)) {
            if (!(hdf.getChild("obs") instanceof Group obs) || !(hdf.getChild("obsm") instanceof Group obsm))
                throw new IOException("Use H5AD with /obs and /obsm groups. Re-export legacy compound tables or supply TSV");
            String[] ids = cells(GsMapObs.index(obs));
            String key = current && obsm.getChild(basis) != null ? basis : "X_" + basis;
            if (!(obsm.getChild(key) instanceof Dataset ds))
                throw new IOException("Missing dense /obsm/" + key + ". Check --basis and --profile");
            long[] shape = ds.getDimensionsAsLong();
            if (shape.length != 2 || shape[0] != ids.length || shape[1] > Integer.MAX_VALUE)
                throw new IOException("Expected dense cells-by-components coordinates aligned to /obs");
            int a = position(pair[0],basis,(int)shape[1]), b = position(pair[1],basis,(int)shape[1]);
            double[] x = vector(ds,a,ids.length);
            double[] y = b == a ? x : vector(ds,b,ids.length);
            var levels = new LinkedHashMap<String,Integer>();
            int[] codes = new int[ids.length];
            if (groupby == null) levels.put("",0);
            else readGroups(obs,groupby,levels,codes);
            return new ScanpyDensityInput(ids,x,y,codes,List.copyOf(levels.keySet()),key,a,b);
        }
    }

    private static double[] vector(Dataset ds, int column, int size) throws IOException {
        double[] values = new double[size];
        for (int row=0; row<size;) {
            int n = Math.min(65536,size-row);
            Object block = ds.getDataFlat(new long[]{row,column},new int[]{n,1});
            if (Array.getLength(block) != n) throw new IOException("Incomplete H5AD coordinate column");
            for (int i=0; i<n; i++) {
                if (!(Array.get(block,i) instanceof Number value) || !Double.isFinite(value.doubleValue()))
                    throw new IOException("Use finite numeric embedding coordinates");
                values[row+i] = value.doubleValue();
            }
            row += n;
        }
        return values;
    }

    private static void readGroups(Group obs, String name, Map<String,Integer> levels, int[] codes)
            throws IOException {
        Node node = obs.getChild(name);
        Dataset categories = null, encoded = null;
        if (node instanceof Group g && g.getChild("categories") instanceof Dataset labels
                && g.getChild("codes") instanceof Dataset indices) {
            categories = labels;
            encoded = indices;
        } else if (node instanceof Dataset indices && obs.getChild("__categories") instanceof Group legacy
                && legacy.getChild(name) instanceof Dataset labels) {
            categories = labels;
            encoded = indices;
        }
        if (categories != null) {
            if (categories.getDimensions().length != 1 || encoded.getDimensions().length != 1
                    || encoded.getSize() != codes.length)
                throw new IOException("Invalid categorical dimensions. Check /obs/" + name);
            Object labels = categories.getDataFlat(), indices = encoded.getDataFlat();
            for (int i=0; i<Array.getLength(labels); i++)
                if (levels.putIfAbsent(label(Array.get(labels,i)),i) != null)
                    throw new IOException("Duplicate H5AD category");
            for (int i=0; i<codes.length; i++) {
                Object value = Array.get(indices,i);
                if (!(value instanceof Number number) || value instanceof Float || value instanceof Double
                        || number.longValue() < -1 || number.longValue() >= levels.size())
                    throw new IOException("Invalid H5AD category code at observation " + (i+1));
                codes[i] = number.intValue();
            }
            return;
        }
        // Scanpy's default assignment mode sanitizes repeated string columns into categories.
        Object[] labels = GsMapObs.column(obs,name);
        if (labels.length != codes.length) throw new IOException("H5AD group length differs from /obs");
        for (int i=0; i<codes.length; i++) {
            if (labels[i] == null) codes[i] = -1;
            else if (labels[i] instanceof String s) codes[i] = levels.computeIfAbsent(label(s),k -> levels.size());
            else throw new IOException("Convert numeric labels to a categorical column before running Scanpy");
        }
        if (levels.size() == codes.length)
            throw new IOException("Use an explicit categorical grouping instead of unique strings");
    }
}
