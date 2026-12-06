/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Reads the normalized UTF-8 tables produced by the GISTIC report command. */
final class GisticTable implements Closeable {
    private final BufferedReader reader;
    private final Map<String,Integer> index = new LinkedHashMap<>();
    private final Path path;
    private String[] row;
    private long line = 1;

    GisticTable(Path path,String... required) throws IOException {
        this.path=path;
        reader=FollowupSupport.textReader(path);
        try {
            String header=reader.readLine();
            if (header==null) throw new IOException("Missing header in "+path);
            String[] names=header.split("\t",-1);
            for (int i=0;i<names.length;i++) if (index.putIfAbsent(names[i],i)!=null) throw new IOException("Duplicate field "+names[i]+" in "+path);
            for (String name:required) if (!index.containsKey(name)) throw new IOException("Missing field "+name+" in "+path);
        } catch (IOException | RuntimeException error) { reader.close(); throw error; }
    }
    boolean next() throws IOException {
        String text=reader.readLine();
        if (text==null) return false;
        line++;
        row=text.split("\t",-1);
        if (row.length!=index.size()) throw new IOException("Unexpected field count at "+path+":"+line);
        return true;
    }
    String get(String key) { return row[index.get(key)]; }
    String optional(String key) { return index.containsKey(key) ? get(key) : ""; }
    @Override public void close() throws IOException { reader.close(); }

    static boolean missing(String x) {
        return x.isBlank() || x.equalsIgnoreCase("NA") || x.equalsIgnoreCase("NaN") || x.equals(".");
    }
    static String chromosome(String chr) {
        return chr.regionMatches(true,0,"chr",0,3) ? chr.substring(3).toUpperCase(Locale.ROOT) : chr.toUpperCase(Locale.ROOT);
    }
    static boolean finiteDecimal(String x) { return !missing(x) && Double.isFinite(Double.parseDouble(x)); }
    static String text(double x) { return Double.isFinite(x) ? Double.toString(x) : ""; }
}
