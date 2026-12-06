/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.*;

/** WashU's colon notation is one-based; its interval objects and BED files are zero-based, half-open. */
record WashuRegion(String chrom,long start,long end) {
    private static final Pattern POSITION=Pattern.compile("^(.+):([0-9,]+)-([0-9,]+)$");

    WashuRegion {
        if (chrom==null || chrom.isBlank() || chrom.chars().anyMatch(Character::isWhitespace) || start<0 || end<=start)
            throw new IllegalArgumentException("Expected a nonempty chromosome interval with 0 <= BED start < end");
    }

    static WashuRegion parse(String input) {
        String text=input.strip();
        Matcher m=POSITION.matcher(text);
        if (m.matches()) {
            long first=Long.parseLong(m.group(2).replace(",",""));
            return new WashuRegion(m.group(1),Math.max(0,first-1),Long.parseLong(m.group(3).replace(",","")));
        }
        String[] fields=text.split("\\s+");
        if (fields.length==3) return bed(fields);
        throw new IllegalArgumentException("Use chr:start-end for one-based browser positions or 'chr start end' for BED coordinates");
    }

    static WashuRegion bed(String[] fields) {
        return new WashuRegion(fields[0],Long.parseLong(fields[1]),Long.parseLong(fields[2]));
    }

    String position() { return chrom+":"+(start+1)+"-"+end; }

    boolean overlaps(WashuRegion other) { return chrom.equals(other.chrom) && start<other.end && other.start<end; }

    static String genome(String value) {
        if (value.isBlank() || value.chars().anyMatch(Character::isWhitespace)) throw new IllegalArgumentException("Supply the coordinate assembly with --genome");
        return switch(value.toLowerCase(Locale.ROOT)) {
            case "grch38","hg38" -> "hg38";
            case "grch37","hg19" -> "hg19";
            default -> value;
        };
    }

    record Locus(String name,WashuRegion region) {}

    static List<Locus> loci(Map<String,String> opts) throws IOException {
        if (opts.containsKey("region")==opts.containsKey("loci")) throw new IOException("Select either --region or --loci BED");
        if (opts.containsKey("region")) {
            WashuRegion region=parse(opts.get("region"));
            return List.of(new Locus(region.position(),region));
        }
        return readBed(WashuCli.file(opts,"loci"));
    }

    static List<Locus> readBed(Path path) throws IOException {
        var regions=new ArrayList<Locus>();
        try(var reader=WashuTracks.reader(path)) {
            String line;
            for (int i=1;(line=reader.readLine())!=null;i++) {
                if (WashuTracks.header(line)) continue;
                String[] fields=line.split("\t",-1);
                try {
                    if (fields.length<3) throw new IllegalArgumentException("Expected tab-delimited BED3 or BED4");
                    WashuRegion r=bed(fields);
                    String name=fields.length>3 && !fields[3].isBlank() ? fields[3] : r.position();
                    regions.add(new Locus(name,r));
                } catch (IllegalArgumentException e) { throw new IOException(path+" line "+i+". "+e.getMessage(),e); }
            }
        }
        if (regions.isEmpty()) throw new IOException("No query intervals in "+path);
        return regions;
    }
}