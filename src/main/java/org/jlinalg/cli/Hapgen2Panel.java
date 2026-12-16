/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Streams one selected VCF chromosome to Oxford's separate legend and binary-allele haplotype rows. */
final class Hapgen2Panel {
    private Hapgen2Panel() {}

    static void prepare(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        var sampleIds = ids(Path.of(FollowupSupport.required(opts,"samples")));
        var variants = opts.containsKey("variants") ? ids(Path.of(opts.get("variants"))) : null;
        var seen = new HashSet<String>();
        var map = opts.containsKey("map") ? new GeneticMap(Path.of(opts.get("map"))) : null;
        int records = 0, selected = 0, unsupported = 0, columns = 0;
        long last = 0;
        double lastCm = 0;
        String chromosome = null;
        List<Integer> indices = null;
        try (var in = FollowupSupport.textReader(Path.of(FollowupSupport.required(opts,"vcf")));
             var haps = Files.newBufferedWriter(dir.resolve("panel.haps"));
             var legend = Files.newBufferedWriter(dir.resolve("panel.legend"));
             var samples = Files.newBufferedWriter(dir.resolve("panel.sample"));
             var mapOut = map == null ? null : Files.newBufferedWriter(dir.resolve("panel.map"))) {
            legend.write("id position a0 a1\n");
            if (mapOut != null) mapOut.write("position COMBINED_rate(cM/Mb) Genetic_Map(cM)\n");
            String row;
            while ((row = in.readLine()) != null) {
                if (row.startsWith("##")) continue;
                if (row.startsWith("#CHROM\t")) {
                    if (indices != null) throw new IOException("Repeated VCF header");
                    String[] header = row.split("\t",-1);
                    if (header.length < 10 || !header[8].equals("FORMAT")) throw new IOException("Expected sample GT columns");
                    columns = header.length;
                    indices = sampleIndices(header,sampleIds,samples);
                    continue;
                }
                if (indices == null) throw new IOException("Missing VCF #CHROM header");
                String[] f = row.split("\t",-1);
                if (f.length != columns) throw new IOException("VCF sample/column count changed at record " + (records+1));
                records++;
                if (variants != null && !variants.contains(f[2])) continue;
                if (!snp(f[3]) || !snp(f[4]) || f[3].equals(f[4])) {
                    if (variants != null) throw new IOException("Requested marker is not a biallelic SNP: " + f[2]);
                    unsupported++; continue;
                }
                if (!f[0].matches("(?:chr)?(?:[1-9]|1[0-9]|2[0-2])"))
                    throw new IOException("Supply an autosomal VCF subset; encountered " + f[0]);
                if (chromosome == null) chromosome = f[0];
                if (!chromosome.equals(f[0])) throw new IOException("Supply one chromosome per panel");
                long position = Long.parseLong(f[1]);
                if (position <= last) throw new IOException("Selected coordinates must be unique, positive and increasing: " + position);
                String id = f[2];
                if (id.isBlank() || id.equals(".") || id.indexOf(';')>=0 || !seen.add(id))
                    throw new IOException("Supply unique single SNP IDs at selected sites: " + id);
                int gt = Arrays.asList(f[8].split(":",-1)).indexOf("GT");
                if (gt < 0) throw new IOException("GT field missing at " + id);
                for (int j=0; j<indices.size(); j++) {
                    int column = indices.get(j);
                    String[] fields = f[column].split(":",-1);
                    String value = gt < fields.length ? fields[gt] : "";
                    if (value.length()!=3 || value.charAt(1)!='|' || !allele(value.charAt(0)) || !allele(value.charAt(2)))
                        throw new IOException("Need complete phased diploid 0|1 coding at " + id + ", sample column " + (column-8));
                    if (j>0) haps.write(' ');
                    haps.write(value.charAt(0)); haps.write(' '); haps.write(value.charAt(2));
                }
                haps.write('\n');
                legend.write(id+" "+position+" "+f[3]+" "+f[4]+"\n");
                if (map != null) {
                    double cm = map.at(position);
                    if (selected > 0) writeMap(mapOut,last,1e6*(cm-lastCm)/(position-last),lastCm);
                    lastCm = cm;
                }
                last = position; selected++;
            }
            if (indices == null) throw new IOException("Missing VCF #CHROM header");
            if (variants != null && seen.size()!=variants.size())
                throw new IOException((variants.size()-seen.size())+" requested marker IDs were absent");
            if (selected == 0) throw new VariantScoreAnalysis.Unavailable("No eligible SNPs");
            if (mapOut != null) writeMap(mapOut,last,0,lastCm);
        }
        if (unsupported>0) warnings.add("Omitted " + unsupported + " non-biallelic or non-SNP records.");
        manifest.put("chromosome",chromosome); manifest.put("input_records",records); manifest.put("markers",selected);
        manifest.put("samples",sampleIds.size()); manifest.put("haplotypes",2L*sampleIds.size());
        manifest.put("excluded_non_biallelic_snp",unsupported); manifest.put("map_provided",map!=null);
        if (map!=null) manifest.put("map_flagged_knots_included",map.flagged);
    }

    private static List<Integer> sampleIndices(String[] header, Set<String> requested, BufferedWriter out) throws IOException {
        var indices = new ArrayList<Integer>();
        var seen = new HashSet<String>();
        out.write("ID_1 ID_2 missing\n0 0 0\n");
        for (int i=9; i<header.length; i++) {
            String id=header[i];
            if (id.isBlank() || id.chars().anyMatch(Character::isWhitespace) || !seen.add(id))
                throw new IOException("Empty, repeated or whitespace-containing VCF sample ID");
            if (requested.contains(id)) {
                indices.add(i);
                out.write(id+" "+id+" 0\n");
            }
        }
        if (indices.size()!=requested.size()) throw new IOException("Some requested sample IDs are absent");
        return indices;
    }

    private static Set<String> ids(Path path) throws IOException {
        var ids=new HashSet<String>();
        try (var in=FollowupSupport.textReader(path)) {
            String line;
            while ((line=in.readLine())!=null) {
                String id=line.strip();
                if (id.isEmpty() || id.chars().anyMatch(Character::isWhitespace) || !ids.add(id))
                    throw new IOException("Expected one unique, nonblank ID per line in " + path);
            }
        }
        if (ids.isEmpty()) throw new IOException("Empty ID roster " + path);
        return ids;
    }

    private static boolean allele(char ch) { return ch=='0' || ch=='1'; }
    private static boolean snp(String s) { return s.length()==1 && "ACGT".indexOf(s.charAt(0))>=0; }
    private static void writeMap(BufferedWriter out, long bp, double rate, double cm) throws IOException {
        out.write(bp+" "+rate+" "+cm+"\n");
    }

    private record Knot(long bp,double cm) {}
    private static final class GeneticMap {
        private final List<Knot> points = new ArrayList<>();
        private int next=1;
        private int flagged;
        GeneticMap(Path path) throws IOException {
            try (var in=FollowupSupport.textReader(path)) {
                String header=in.readLine();
                String[] columns=header==null?new String[0]:header.strip().split("\\s+");
                boolean omni=Arrays.equals(columns,new String[]{"Position(bp)","Rate(cM/Mb)","Map(cM)","Filtered"});
                if (!omni && (columns.length!=3 || !Character.isLetter(columns[0].charAt(0))))
                    throw new IOException("Supply a three-column Oxford map header: position, cM/Mb, cumulative cM");
                String line;
                while ((line=in.readLine())!=null) {
                    String[] f=line.strip().split("\\s+");
                    if (f.length!=columns.length) throw new IOException("Unexpected width on recombination map row");
                    if (omni) {
                        if (f[3].equals("1")) flagged++;
                        else if (!f[3].equals("0")) throw new IOException("Expected the IGSR Omni Filtered flag to be 0 or 1");
                    }
                    long bp=Long.parseLong(f[0]);
                    double rate=Double.parseDouble(f[1]), cm=Double.parseDouble(f[2]);
                    if (bp<0 || !Double.isFinite(rate) || rate<0 || !Double.isFinite(cm) || cm<0)
                        throw new IOException("Map position, rate and cumulative cM must be nonnegative and finite");
                    if (!points.isEmpty()) {
                        var prev=points.get(points.size()-1);
                        if (bp<=prev.bp || cm<prev.cm) throw new IOException("Map requires increasing bp and nondecreasing cM");
                    }
                    points.add(new Knot(bp,cm));
                }
            }
            if (points.size()<2) throw new IOException("Need at least two map knots");
        }
        double at(long bp) throws IOException {
            if (bp<points.get(0).bp || bp>points.get(points.size()-1).bp)
                throw new IOException("Marker outside recombination map coverage at " + bp);
            while (points.get(next).bp<bp) next++;
            Knot left=points.get(next-1), right=points.get(next);
            if (bp==right.bp) return right.cm;
            return left.cm + ((double)(bp-left.bp)/(right.bp-left.bp))*(right.cm-left.cm);
        }
    }
}
