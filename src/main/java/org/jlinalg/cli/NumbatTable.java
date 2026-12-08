/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.*;

final class NumbatTable implements AutoCloseable {
    private final CSVParser parser;
    private final Iterator<CSVRecord> rows;
    private final Set<String> fields;

    NumbatTable(Path path,String... fields) throws IOException {
        this(path,CSVFormat.TDF,fields);
    }
    NumbatTable(Path path,CSVFormat format,String... fields) throws IOException {
        var reader=FollowupSupport.textReader(path);
        try {
            parser=format.builder().setHeader().setSkipHeaderRecord(true)
                    .setIgnoreEmptyLines(true).get().parse(reader);
            this.fields=new HashSet<>(parser.getHeaderNames());
            if (this.fields.size()!=parser.getHeaderNames().size())
                throw new IOException("Duplicate TSV column in "+path.getFileName());
            require(fields); rows=parser.iterator();
        } catch (Exception ex) {reader.close();throw ex;}
    }
    boolean has(String field) {return fields.contains(field);}
    void require(String... fields) throws IOException {
        for (String field:fields) if (!has(field)) throw new IOException("Missing TSV column "+field);
    }
    CSVRecord next() throws IOException {
        if (!rows.hasNext()) return null;
        CSVRecord row=rows.next();
        if (!row.isConsistent()) throw new IOException("Inconsistent number of columns at data row "+row.getRecordNumber());
        return row;
    }
    static boolean missing(String text) {return text.isBlank() || text.equals("NA") || text.equals(".") || text.equals("NaN");}
    static long count(CSVRecord row,String field) throws IOException {
        try {
            long n=Long.parseLong(row.get(field));
            if (n>=0) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected nonnegative integer "+field+" at data row "+row.getRecordNumber());
    }
    static double numeric(String text,String field,boolean allowNegativeInfinity) throws IOException {
        if (allowNegativeInfinity && (text.equals("-Inf") || text.equals("-Infinity"))) return Double.NEGATIVE_INFINITY;
        try {double x=Double.parseDouble(text);if (Double.isFinite(x)) return x;}
        catch (NumberFormatException ignored) {}
        throw new IOException("Invalid "+field+" value "+text);
    }
    static double logAdd(double x,double y) {
        if (x==Double.NEGATIVE_INFINITY) return y;
        if (y==Double.NEGATIVE_INFINITY) return x;
        return Math.max(x,y)+Math.log1p(Math.exp(-Math.abs(x-y)));
    }
    static double logSum(double... values) {
        double sum=Double.NEGATIVE_INFINITY;
        for (double value:values) sum=logAdd(sum,value);
        return sum;
    }
    @Override public void close() throws IOException {parser.close();}
}
