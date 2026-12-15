/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.apache.commons.math3.util.ResizableDoubleArray;

final class GgdistData {
    private GgdistData() {}

    record Transform(boolean log, double lower, double upper, double limitLow, double limitHigh) {
        Transform(boolean log,double lower,double upper) { this(log,lower,upper,Double.NEGATIVE_INFINITY,Double.POSITIVE_INFINITY); }
        static Transform parse(Map<String,String> o) {
            boolean log = switch (o.getOrDefault("scale","identity")) {
                case "identity" -> false;
                case "log10" -> true;
                default -> throw new IllegalArgumentException("Use --scale identity or log10");
            };
            double low = o.containsKey("lower") ? FollowupSupport.number(o,"lower",0) : Double.NEGATIVE_INFINITY;
            double high = o.containsKey("upper") ? FollowupSupport.number(o,"upper",0) : Double.POSITIVE_INFINITY;
            if (low > high) throw new IllegalArgumentException("Require --lower <= --upper");
            double limitLow = o.containsKey("limit-lower") ? FollowupSupport.number(o,"limit-lower",0) : Double.NEGATIVE_INFINITY;
            double limitHigh = o.containsKey("limit-upper") ? FollowupSupport.number(o,"limit-upper",0) : Double.POSITIVE_INFINITY;
            if (limitLow > limitHigh) throw new IllegalArgumentException("Require --limit-lower <= --limit-upper");
            return new Transform(log,low,high,limitLow,limitHigh);
        }
        double apply(double v) {
            double clipped = Math.max(lower,Math.min(upper,v));
            if (clipped < limitLow || clipped > limitHigh) return Double.NaN;
            return log ? Math.log10(clipped) : clipped;
        }
        double original(double v) { return log ? Math.pow(10,v) : v; }
    }
    record Group(String name,double[] values,long input,long omitted,long below,long above,long censored) {}
    private static final class Builder {
        final ResizableDoubleArray values = new ResizableDoubleArray();
        long input, omitted, below, above, censored;
        void add(double raw, Transform tr) {
            input++;
            double value = tr.apply(raw);
            double clipped = Math.max(tr.lower(),Math.min(tr.upper(),raw));
            if (clipped < tr.limitLow() || clipped > tr.limitHigh()) censored++;
            if (raw < tr.lower()) below++;
            if (raw > tr.upper()) above++;
            if (Double.isFinite(value)) values.addElement(value);
            else omitted++;
        }
    }
    static Path file(Map<String,String> o, String key, Map<String,Object> manifest) throws IOException {
        Path file = Path.of(FollowupSupport.required(o,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Supply the --" + key + " file at " + file);
        manifest.put(key + "_sha256",FollowupSupport.hash(file));
        return file;
    }
    static int column(Map<String,Integer> columns,String name) throws IOException {
        Integer i = columns.get(name);
        if (i == null) throw new IOException("Missing input column '" + name + "'. Check the table and column options");
        return i;
    }
    static void size(CSVRecord row,int expected) throws IOException {
        if (row.size() != expected) throw new IOException("Expected " + expected + " fields on data row " + row.getRecordNumber());
    }
    static double number(String f) {
        return switch (f.strip()) {
            case "", ".", "NA", "NaN" -> Double.NaN;
            case "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(f.strip());
        };
    }
    static double[] widths(String option) {
        String[] tokens = option.split(",",-1);
        double[] result = new double[tokens.length];
        for (int i = 0; i < tokens.length; i++) {
            result[i] = Double.parseDouble(tokens[i].strip());
            if (!(result[i] >= 0 && result[i] <= 1))
                throw new IllegalArgumentException("Each --widths value must be in [0,1]");
        }
        return result;
    }
    static List<Group> groups(Path input,Map<String,String> o,Transform tr,List<String> warnings) throws Exception {
        var data = new LinkedHashMap<String,Builder>();
        try (var reader = GwasE2gTsv.open(input)) {
            var header = GenomeStudioInputs.header(reader,input);
            var columns = header.names();
            int val = column(columns,o.getOrDefault("value","value"));
            int key = o.containsKey("group") ? column(columns,o.get("group")) : -1;
            try (var rows = header.format().parse(reader)) {
                for (var row : rows) {
                    size(row,columns.size());
                    String group = key < 0 ? "all" : row.get(key);
                    var builder = data.computeIfAbsent(group,x -> new Builder());
                    try { builder.add(number(row.get(val)),tr); }
                    catch (NumberFormatException ex) { throw new IOException("Expected a numeric measurement on data row " + row.getRecordNumber(),ex); }
                }
            }
        }
        var groups = new ArrayList<Group>();
        for (var entry : data.entrySet()) {
            Builder b = entry.getValue();
            if (b.omitted > 0) warnings.add("Group '" + entry.getKey() + "' omitted " + b.omitted + " missing, nonfinite or out-of-limit observations.");
            if (b.values.getNumElements() > 0) groups.add(new Group(entry.getKey(),b.values.getElements(),b.input,b.omitted,b.below,b.above,b.censored));
        }
        if (groups.isEmpty()) throw new IOException("No finite observations after clipping and transformation. Check --value, --scale and the input table");
        return groups;
    }
}
