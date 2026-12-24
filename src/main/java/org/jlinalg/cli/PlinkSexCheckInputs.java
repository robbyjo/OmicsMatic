/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import org.jlinalg.genetics.PlinkBedDataset.Sample;

/** Bounded optional tables for the PLINK 1.9 sex-check profile. */
final class PlinkSexCheckInputs {
    private PlinkSexCheckInputs() {}
    static final Pattern SPACE=Pattern.compile("[ \t]+");
    private static final int LIMIT=1_000_000;
    private static final long MAX=128L<<20;

    static String chromosome(String field) throws IOException {
        String label=field.toUpperCase(Locale.ROOT);
        if (label.startsWith("CHR")) label=label.substring(3);
        return switch (label) {
            case "23","X" -> "X";
            case "24","Y" -> "Y";
            case "25","XY" -> "XY";
            case "26","MT","M","0" -> "OTHER";
            default -> {
                if (label.isEmpty() || label.length()>2 || !label.chars().allMatch(c -> c>='0' && c<='9')
                        || Integer.parseInt(label)>22)
                    throw new IOException("Expected human PLINK chromosome codes. Check " + field);
                yield "OTHER";
            }
        };
    }

    static InputStream table(Path p) throws IOException {
        if (Files.size(p)>MAX) throw new IOException("Use an uncompressed optional table within 128 MiB");
        return PlinkGlmInputs.limited(p,MAX);
    }

    static String line(InputStream in) throws IOException { return PlinkGlmInputs.line(in,16_384); }

    static void checkFam(Path path, int count) throws IOException {
        int i=0;
        try (var in=PlinkGlmInputs.limited(path,Files.size(path))) {
            for (String line; (line=line(in))!=null;) {
                if (line.isBlank()) continue;
                String[] fields=SPACE.split(line.strip());
                if (fields.length!=6 || !Set.of("0","1","2").contains(fields[4]))
                    throw new IOException("Use literal 0, 1 or 2 for recorded FAM sex at row "+(i+1));
                i++;
            }
        }
        if (i!=count) throw new IOException("FAM sample count changed");
    }

    static Set<String> extract(Path file) throws IOException {
        if (file==null) return null;
        var ids=new HashSet<String>();
        try (var in=table(file)) {
            for (String s; (s=line(in))!=null;) {
                s=s.strip();
                if (s.isEmpty() || SPACE.matcher(s).find() || ids.size()>=LIMIT || !ids.add(s))
                    throw new IOException("Use one distinct marker ID per line in --extract, at most one million");
            }
        }
        if (ids.isEmpty()) throw new IOException("Empty marker list. Check --extract");
        return ids;
    }

    private record Id(String fid,String iid) {}

    static int[] reported(Path file, List<Sample> samples) throws IOException {
        if (file==null) return null;
        var pending=new HashMap<Id,Integer>();
        int[] reported=new int[samples.size()];
        for (int i=0;i<samples.size();i++) {
            var s=samples.get(i);
            pending.put(new Id(s.familyId(),s.individualId()),i);
        }
        try (var in=table(file)) {
            if (!"FID\tIID\tSEX".equals(line(in))) throw new IOException("Expected FID, IID, SEX TSV for --p210-sex");
            for (String s; (s=line(in))!=null;) {
                String[] f=s.split("\t",-1);
                if (f.length!=3 || !Set.of("0","1","2").contains(f[2]))
                    throw new IOException("Use phenotype sex codes 0 (unknown), 1, 2 for P210");
                Integer index=pending.remove(new Id(f[0],f[1]));
                if (index==null) throw new IOException("Unknown or repeated FID/IID in --p210-sex");
                reported[index]=Integer.parseInt(f[2]);
            }
        }
        if (!pending.isEmpty()) throw new IOException("Supply one phenotype sex per FAM pair, including unknowns");
        return reported;
    }

    /** Map a PLINK .frq estimate onto the original BIM A2, even when the report swaps alleles. */
    record Frequency(String a1,String a2,double p) {
        Double align(String b1,String b2) throws IOException {
            if (b1.equals("0") && b2.equals("0")) return null;
            boolean direct=(a1.equals(b1) || b1.equals("0")) && (a2.equals(b2) || b2.equals("0"));
            boolean reverse=(a1.equals(b2) || b2.equals("0")) && (a2.equals(b1) || b1.equals("0"));
            if (direct) return 1-p;
            if (reverse) return p;
            if (a1.equals("0") && p==0) {
                if (b1.equals(a2)) return 0.;
                if (b2.equals(a2)) return 1.;
            }
            throw new IOException("Frequency allele mismatch. Match BIM alleles to --read-freq without strand guessing");
        }
    }

    static Map<String,Frequency> frequencies(Path file) throws IOException {
        var map=new HashMap<String,Frequency>();
        if (file==null) return map;
        try (var in=table(file)) {
            String h=line(in);
            if (h==null || !Arrays.equals(SPACE.split(h.strip()),"CHR SNP A1 A2 MAF NCHROBS".split(" ")))
                throw new IOException("Use a six-column PLINK 1 .frq file with CHR SNP A1 A2 MAF NCHROBS");
            for (String s; (s=line(in))!=null;) {
                var f=SPACE.split(s.strip());
                if (f.length!=6) throw new IOException("Malformed --read-freq record");
                if (!f[0].equals("0") && !chromosome(f[0]).equals("X")) continue;
                String a1=f[2], a2=f[3];
                if (a1.equals("0") && a2.equals("0")) continue;
                if (a1.equals(a2)) throw new IOException("Repeated .frq allele for "+f[1]);
                double p=Double.parseDouble(f[4]);
                if (!(p>=0 && p<=1) || Long.parseLong(f[5])<0)
                    throw new IOException("Expected frequency in [0,1] and nonnegative NCHROBS");
                var freq=p>.5 ? new Frequency(a2,a1,1-p) : new Frequency(a1,a2,p);
                if (map.size()>=LIMIT || map.put(f[1],freq)!=null)
                    throw new IOException("Supply unique X SNP IDs in --read-freq, at most one million");
            }
        }
        if (map.isEmpty()) throw new IOException("No X entries in --read-freq. Check chromosome labels");
        return map;
    }
}
