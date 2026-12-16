/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.nio.file.Files;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;

/** Streaming dimension checks on Oxford panel inputs and scientific products. */
final class Hapgen2Tables {
    private Hapgen2Tables() {}

    static Map<String,Object> reference(Path haps, Path legend, Path map, int start, int end,
                                        Set<Integer> disease) throws IOException {
        int rows=0, selected=0, previous=0, width=0;
        Set<Integer> observed=new HashSet<>();
        try (var legends=FollowupSupport.textReader(legend); var alleles=FollowupSupport.textReader(haps)) {
            if (legends.readLine()==null) throw new IOException("Empty Oxford legend; supply a header and one row per marker");
            for (String row; (row=legends.readLine())!=null;) {
                String[] fields=row.strip().split("\\s+");
                if (fields.length!=4) throw new IOException("Expected four Oxford legend fields at row "+(rows+2));
                int bp=Integer.parseInt(fields[1]);
                if (bp<=0 || bp<previous) throw new IOException("Legend positions must be positive and ordered");
                previous=bp; rows++;
                String calls=alleles.readLine();
                if (calls==null) throw new IOException("Haplotype table ended before legend at marker "+rows);
                int columns=alleles(calls);
                if (columns<2 || (rows>1 && columns!=width)) throw new IOException("Inconsistent or insufficient reference haplotype columns at marker "+rows);
                width=columns;
                if (bp>=start && bp<=end) selected++;
                if (disease.contains(bp)) {
                    if (!observed.add(bp)) throw new IOException("Ambiguous multiple markers at risk position "+bp);
                    if (calls.indexOf('0')<0 || calls.indexOf('1')<0) throw new IOException("Risk marker "+bp+" is monomorphic. Select a segregating marker from this reference panel");
                }
            }
            if (alleles.readLine()!=null) throw new IOException("Haplotype table has more rows than the legend");
        }
        if (selected==0) throw new VariantScoreAnalysis.Unavailable("No reference markers in the requested base-pair interval");
        if (!observed.equals(disease)) throw new IOException("Risk position missing from the Oxford legend. Use the same assembly and reference panel");
        int rates=0, last=0; double lastCm=Double.NEGATIVE_INFINITY;
        int mapColumns;
        try (var in=FollowupSupport.textReader(map)) {
            String header=in.readLine();
            if (header==null) throw new IOException("Empty genetic map");
            String[] names=header.strip().split("\\s+");
            mapColumns=names.length;
            if (mapColumns!=3 && !(mapColumns==4 && names[3].equalsIgnoreCase("Filtered")))
                throw new IOException("Supply the three-column Oxford genetic map or the IGSR four-column map with trailing Filtered flag");
            for (String line; (line=in.readLine())!=null;) {
                String[] f=line.strip().split("\\s+");
                if (f.length!=mapColumns) throw new IOException("Inconsistent number of fields in genetic map at row "+(rates+2));
                if (mapColumns==4 && !f[3].equals("0") && !f[3].equals("1"))
                    throw new IOException("Expected IGSR Filtered indicator 0 or 1 at genetic map row "+(rates+2));
                int pos=Integer.parseInt(f[0]); double rate=Double.parseDouble(f[1]), cm=Double.parseDouble(f[2]);
                if (pos<0 || (rates>0 && pos<=last) || !Double.isFinite(rate) || rate<0 || !Double.isFinite(cm) || cm<lastCm)
                    throw new IOException("Invalid or unordered values in genetic map at row "+(rates+2));
                last=pos; lastCm=cm; rates++;
            }
        }
        if (rates<2) throw new IOException("Supply at least two genetic map knots");
        return Map.of("legend_markers",rows,"interval_markers",selected,"reference_haplotypes",width,"map_knots",rates,"map_columns",mapColumns);
    }

    private static int alleles(String line) throws IOException {
        int count=0; boolean separator=true;
        for (int i=0;i<line.length();i++) {
            char c=line.charAt(i);
            if (Character.isWhitespace(c)) separator=true;
            else {
                if (!separator || (c!='0' && c!='1')) throw new IOException("Expected space-separated 0/1 alleles in Oxford haplotypes");
                count++; separator=false;
            }
        }
        return count;
    }

    static int tags(Path file, Path legend, int start, int end) throws IOException {
        Set<Integer> requested=new HashSet<>();
        try (var in=FollowupSupport.textReader(file)) {
            for (String row; (row=in.readLine())!=null;) {
                int pos=Integer.parseInt(row.strip());
                if (pos<=0 || !requested.add(pos)) throw new IOException("Tag marker positions must be positive and unique");
            }
        }
        if (requested.isEmpty()) throw new IOException("Empty tag list. Supply positions or omit --tags");
        int selected=0;
        try (var in=FollowupSupport.textReader(legend)) {
            in.readLine();
            for (String row; (row=in.readLine())!=null;) {
                String[] f=row.strip().split("\\s+",3);int pos=Integer.parseInt(f[1]);
                if (requested.remove(pos) && pos>=start && pos<=end) selected++;
            }
        }
        if (!requested.isEmpty()) throw new IOException("Tag positions absent from the Oxford legend; verify chromosome and assembly");
        return selected;
    }

    private static int tokens(String text) {
        int count=0; boolean space=true;
        for (int i=0;i<text.length();i++) {
            boolean now=Character.isWhitespace(text.charAt(i));
            if (space && !now) count++;
            space=now;
        }
        return count;
    }

    private static void rows(Path file, int skip, int expectedRows, long width) throws IOException {
        if (!Files.isRegularFile(file)) throw new IOException("Missing original scientific product "+file.getFileName());
        try (var in=FollowupSupport.textReader(file)) {
            for (int i=0;i<skip;i++) if (in.readLine()==null) throw new IOException("Incomplete header in "+file.getFileName());
            int n=0;
            for (String line; (line=in.readLine())!=null;) {
                if (tokens(line)!=width) throw new IOException("Unexpected width in "+file.getFileName()+" at data row "+(n+1));
                n++;
            }
            if (n!=expectedRows) throw new IOException("Unexpected number of rows in "+file.getFileName()+", found "+n+" and expected "+expectedRows);
        }
    }

    static void outputs(Path dir, String suffix, boolean noHaps, boolean noGens, int markers,
                        int controls, int cases, int tags) throws IOException {
        if (!noHaps) rows(dir.resolve("result.legend"),1,markers,4);
        for (String group : new String[]{"controls","cases"}) {
            int n=group.equals("controls")?controls:cases;
            String prefix="result."+group+".";
            rows(dir.resolve(prefix+"sample"),2,n,4);
            if (!noHaps) rows(dir.resolve(prefix+"haps"+suffix),0,markers,2L*n);
            if (!noGens) rows(dir.resolve(prefix+"gen"+suffix),0,markers,5L+3L*n);
            if (tags>=0) rows(dir.resolve(prefix+"tags.gen"+suffix),0,tags,5L+3L*n);
        }
    }
}
