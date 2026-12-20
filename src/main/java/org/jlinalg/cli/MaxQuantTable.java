/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

/** Literal MaxQuant tab exports, with names matched exactly and no CSV unquoting. */
final class MaxQuantTable implements AutoCloseable {
    private final BufferedReader reader;
    private final String name;
    private final Map<String,Integer> columns = new HashMap<>();
    private final String[] header;
    private String[] fields;
    private long line = 1;

    MaxQuantTable(Path source) throws IOException {
        name = source.getFileName().toString();
        reader = FollowupSupport.textReader(source);
        try {
            String first = reader.readLine();
            require(first != null,"Empty table");
            header = first.replaceFirst("^\ufeff","").split("\t",-1);
            for (int i=0;i<header.length;i++) {
                String key = header[i];
                require(!key.isBlank() && !key.contains("\ufffd") && columns.put(key,i)==null,
                        "Blank or duplicate column "+key);
            }
        } catch (IOException | RuntimeException e) {
            reader.close();
            throw e;
        }
    }

    void require(boolean ok, String reason) throws IOException {
        if (!ok) throw new IOException(name+" line "+line+". "+reason);
    }

    boolean next() throws IOException {
        String value = reader.readLine();
        if (value == null) return false;
        line++;
        fields = value.split("\t",-1);
        require(fields.length == header.length && !value.contains("\ufffd"),"Check column count and UTF-8");
        return true;
    }

    void need(String... names) throws IOException {
        for (String key : names) require(columns.containsKey(key),"Missing column "+key);
    }

    List<String> header() { return List.of(header); }

    List<String> row() { return List.of(fields); }

    String[] channels(String first) throws IOException {
        require(header.length >= 2 && header[0].equals(first),"Expected "+first+" followed by channel names");
        return Arrays.copyOfRange(header,1,header.length);
    }

    String get(String key) throws IOException {
        Integer col = columns.get(key);
        if (col == null) throw new IOException(name+" missing column "+key);
        return fields[col];
    }

    String token(String key) throws IOException {
        String s = get(key);
        require(!s.isBlank() && s.equals(s.strip()) && s.chars().noneMatch(Character::isISOControl),"Invalid "+key);
        return s;
    }

    int id(String key) throws IOException {
        return integer(get(key),key);
    }

    int integer(String s,String key) throws IOException {
        try {
            int value = Integer.parseInt(s);
            if (value >= 0 && Integer.toString(value).equals(s)) return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException(name+" line "+line+". Invalid nonnegative integer in "+key);
    }

    int[] ids(String key) throws IOException {
        String raw = get(key);
        if (raw.isEmpty()) return new int[0];
        String[] parts = raw.split(";",-1);
        int[] result = new int[parts.length];
        Set<Integer> seen = new HashSet<>();
        for (int i=0;i<parts.length;i++) {
            result[i] = integer(parts[i],key);
            require(seen.add(result[i]),"Duplicate link in "+key);
        }
        return result;
    }

    double number(String key) throws IOException {
        String s = get(key);
        try {
            double value = Double.parseDouble(s);
            if (Double.isFinite(value) && value>=0 && s.equals(s.strip()) &&
                    !s.isEmpty() && Character.isDigit(s.charAt(s.length()-1))
                    && s.indexOf('x')<0 && s.indexOf('X')<0 && s.charAt(0)!='-') return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException(name+" line "+line+". Expected a nonnegative measurement in "+key);
    }

    double[] numbers(String[] names) throws IOException {
        double[] result = new double[names.length];
        for (int i=0;i<names.length;i++) result[i]=number(names[i]);
        return result;
    }

    void reporters(String[] names) throws IOException {
        need(names);
        for (String column : columns.keySet())
            require(!column.startsWith("Reporter intensity ") || Arrays.asList(names).contains(column),
                    "Use one TMT10 plex with channels 1 through 10. Unexpected "+column);
    }

    @Override public void close() throws IOException { reader.close(); }
}
