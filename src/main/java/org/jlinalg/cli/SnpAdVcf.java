/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.charset.StandardCharsets;
import java.util.zip.GZIPInputStream;
import java.util.*;
import org.jlinalg.genetics.GenomicIntervals;

/** Study-level processing of snpAD's single-base diploid VCF records. */
final class SnpAdVcf {
    private SnpAdVcf() {}
    static final String HELP = """
        snpad filter-calls --vcf FILE --mappable-bed BED --depth-field INFO/DP|FORMAT/DP
            --quality-field QUAL|FORMAT/GQ [--min-depth 4] [--max-depth N] [--min-quality 30] --out NEW
        snpad heterozygosity --vcf FILE [--regions-bed BED] --out NEW
        """;
    private static final List<String> VCF_HEADER = List.of("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT");

    // VCF and BED inputs may be ordinary gzip or multi-member BGZF.
    private static BufferedReader openText(Path path) throws IOException {
        var stream = new BufferedInputStream(Files.newInputStream(path));
        try {
            stream.mark(2);
            boolean gzip = stream.read() == 0x1f && stream.read() == 0x8b;
            stream.reset();
            return new BufferedReader(new InputStreamReader(gzip ? new GZIPInputStream(stream) : stream, StandardCharsets.UTF_8));
        } catch (IOException | RuntimeException e) {
            stream.close();
            throw e;
        }
    }

    private static final class Input implements AutoCloseable {
        final BufferedReader reader;
        final List<String> header = new ArrayList<>();
        List<String> samples;

        Input(Path input) throws IOException {
            reader = openText(input);
            try {
                String line;
                while ((line = reader.readLine()) != null) {
                    header.add(line);
                    if (line.startsWith("##")) continue;
                    List<String> fields = Arrays.asList(line.split("\\t", -1));
                    if (fields.size() < 10 || !fields.subList(0,9).equals(VCF_HEADER))
                        throw new IOException("Expected a VCF header with FORMAT and at least one sample");
                    samples = List.copyOf(fields.subList(9,fields.size()));
                    if (new HashSet<>(samples).size() != samples.size() || samples.stream().anyMatch(String::isBlank))
                        throw new IOException("Missing or repeated VCF sample name");
                    return;
                }
                throw new IOException("Missing #CHROM header in " + input);
            } catch (IOException | RuntimeException e) {
                reader.close();
                throw e;
            }
        }

        Row next() throws IOException {
            String line = reader.readLine();
            if (line == null) return null;
            String[] f = line.split("\\t",-1);
            if (f.length != samples.size()+9 || f[0].isBlank() || f[0].startsWith("#"))
                throw new IOException("VCF record width or chromosome differs from the header");
            long pos = Long.parseLong(f[1]);
            if (pos < 1) throw new IOException("Expected a positive VCF position at " + f[0] + ":" + f[1]);
            if (f[5].equals("9223372036854775808"))
                throw new IOException("Undefined snpAD posterior at " + f[0] + ":" + pos
                    + ". Inspect the error matrices and priors before using this call.");
            Row row = new Row(line,f,pos);
            if (f[4].equals("<NON_REF>") || f[4].equals("<*>") || f[4].equals(".")) {
                String end = row.info("END");
                if (end != null && !end.equals(".") && Long.parseLong(end) > pos)
                    throw new IOException("Supply single-position genotypes; reference block at " + f[0] + ":" + pos);
            }
            return row;
        }

        @Override public void close() throws IOException { reader.close(); }
    }

    private record Row(String line, String[] fields, long pos) {
        String chromosome() { return fields[0]; }

        String info(String key) throws IOException {
            String value = null;
            String prefix = key + "=";
            for (String token : fields[7].split(";")) {
                if (!token.startsWith(prefix)) continue;
                if (value != null) throw new IOException("Duplicate INFO/" + key + " at " + chromosome() + ":" + pos);
                value = token.substring(prefix.length());
            }
            return value;
        }

        int formatIndex(String key) throws IOException {
            String[] tags = fields[8].split(":",-1);
            int index = -1;
            for (int i=0;i<tags.length;i++) {
                if (!key.equals(tags[i])) continue;
                if (index >= 0) throw new IOException("Duplicate FORMAT/" + key + " at " + chromosome() + ":" + pos);
                index = i;
            }
            return index;
        }

        String sampleValue(int sample, int key) {
            if (key < 0) return null;
            String[] values = fields[9+sample].split(":",-1);
            return key < values.length ? values[key] : null;
        }
    }

    private static GenomicIntervals.Index mask(Path bed) throws IOException {
        List<GenomicIntervals.Interval> rows = new ArrayList<>();
        try (var reader = openText(bed)) {
            for (String line; (line=reader.readLine()) != null;) {
                if (line.isBlank() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
                String[] fields = line.split("\\t",4);
                if (fields.length < 3) throw new IOException("Expected chromosome, start and end in " + bed);
                rows.add(new GenomicIntervals.Interval(fields[0],Long.parseLong(fields[1]),Long.parseLong(fields[2]),".","."));
            }
        }
        return new GenomicIntervals.Index(rows);
    }

    private static boolean included(GenomicIntervals.Index mask, Row row) {
        return mask == null || mask.overlapsAny(new GenomicIntervals.Interval(row.chromosome(),row.pos()-1,row.pos(),".","."));
    }

    static Map<String,Object> filter(Map<String,String> opt, Path dest) throws IOException {
        String depth = FollowupSupport.required(opt,"depth-field");
        String quality = FollowupSupport.required(opt,"quality-field");
        if (!Set.of("FORMAT/DP","INFO/DP").contains(depth) || !Set.of("QUAL","FORMAT/GQ").contains(quality))
            throw new IOException("Select INFO/DP or FORMAT/DP for depth and QUAL or FORMAT/GQ for quality");
        int minDepth = FollowupSupport.integer(opt,"min-depth",4,0,Integer.MAX_VALUE);
        int maxDepth = FollowupSupport.integer(opt,"max-depth",Integer.MAX_VALUE,minDepth,Integer.MAX_VALUE);
        double minQuality = FollowupSupport.number(opt,"min-quality",30);
        if (minQuality < 0) throw new IOException("--min-quality must be nonnegative");
        var mask = mask(SnpAdCli.file(opt,"mappable-bed"));
        long seen=0, outside=0, lowDepth=0, highDepth=0, lowQuality=0, noDepth=0, noQuality=0, kept=0;
        var warnings = new ArrayList<String>();
        try (var input = new Input(SnpAdCli.file(opt,"vcf")); var output = Files.newBufferedWriter(dest.resolve("filtered.vcf"))) {
            if (input.samples.size()!=1) throw new IOException("Run the pre-merge filter on one sample per input VCF");
            for (String line : input.header) { output.write(line); output.write('\n'); }
            Row row;
            while ((row=input.next()) != null) {
                seen++;
                if (!included(mask,row)) { outside++; continue; }
                String dp = depth.equals("INFO/DP") ? row.info("DP") : row.sampleValue(0,row.formatIndex("DP"));
                if (dp==null || dp.equals(".")) { noDepth++; continue; }
                long n = Long.parseLong(dp);
                if (n < 0) throw new IOException("Negative depth at " + row.chromosome() + ":" + row.pos());
                if (n < minDepth) { lowDepth++; continue; }
                if (n > maxDepth) { highDepth++; continue; }
                String q = quality.equals("QUAL") ? row.fields()[5] : row.sampleValue(0,row.formatIndex("GQ"));
                if (q==null || q.equals(".")) { noQuality++; continue; }
                double score = Double.parseDouble(q);
                if (!Double.isFinite(score) || score < 0) throw new IOException("Invalid quality at " + row.chromosome() + ":" + row.pos());
                if (score < minQuality) { lowQuality++; continue; }
                output.write(row.line()); output.write('\n'); kept++;
            }
        }
        if (noDepth+noQuality > 0) warnings.add("Some records lack the selected depth or quality field. Check the field selectors and filter-counts.tsv.");
        if (seen > 0 && kept==0) warnings.add("No records met the criteria. Check the mask assembly, exact contig names and selected fields.");
        String counts="input\toutside_mask\tmissing_depth\tbelow_depth\tabove_depth\tmissing_quality\tbelow_quality\tretained\n"
            + seen+"\t"+outside+"\t"+noDepth+"\t"+lowDepth+"\t"+highDepth+"\t"+noQuality+"\t"+lowQuality+"\t"+kept+"\n";
        Files.writeString(dest.resolve("filter-counts.tsv"),counts);
        return Map.of("records",seen,"retained",kept,"depth_field",depth,"quality_field",quality,"warnings",warnings);
    }

    private static final class Counts {
        long homRef, het, homAlt, missing, otherPloidy;
        void observe(String gt, int alleleCount) throws IOException {
            if (gt==null || gt.equals(".")) { missing++; return; }
            String[] tokens = gt.split("[/|]",-1);
            int first=-1; boolean different=false, incomplete=false;
            for (String token : tokens) {
                if (token.equals(".")) { incomplete=true; continue; }
                if (token.isEmpty() || !token.chars().allMatch(c -> c>='0' && c<='9'))
                    throw new IOException("Invalid genotype " + gt);
                int allele = Integer.parseInt(token);
                if (allele >= alleleCount) throw new IOException("Genotype allele outside REF/ALT list: "+gt);
                if (first < 0) first=allele;
                else if (allele!=first) different=true;
            }
            if (incomplete) missing++;
            else if (tokens.length!=2) otherPloidy++;
            else if (different) het++;
            else if (first==0) homRef++;
            else homAlt++;
        }
        void add(Counts other) {
            homRef+=other.homRef; het+=other.het; homAlt+=other.homAlt; missing+=other.missing; otherPloidy+=other.otherPloidy;
        }
        void write(BufferedWriter out,String sample,String chr,String scope) throws IOException {
            long called=homRef+het+homAlt;
            out.write(sample+"\t"+chr+"\t"+homRef+"\t"+het+"\t"+homAlt+"\t"+called+"\t"+missing
                +"\t"+otherPloidy+"\t"+(called==0 ? "NA" : Double.toString((double)het/called))+"\t"+scope+"\n");
        }
    }

    private static Counts[] counts(int n) {
        Counts[] c=new Counts[n];
        Arrays.setAll(c, i -> new Counts());
        return c;
    }

    static Map<String,Object> heterozygosity(Map<String,String> opt,Path dest) throws IOException {
        var mask = opt.containsKey("regions-bed") ? mask(SnpAdCli.file(opt,"regions-bed")) : null;
        long records=0, included=0;
        boolean sawReferenceOnly=false;
        var warnings=new ArrayList<String>();
        try (var input=new Input(SnpAdCli.file(opt,"vcf")); var out=Files.newBufferedWriter(dest.resolve("heterozygosity.tsv"))) {
            var perChromosome=new LinkedHashMap<String,Counts[]>();
            for (Row row; (row=input.next())!=null;) {
                records++;
                if (!included(mask,row)) continue;
                included++;
                String alt=row.fields()[4];
                if (alt.equals(".")) sawReferenceOnly=true;
                int alleles=alt.equals(".")?1:2+(int)alt.chars().filter(c->c==',').count();
                int gt=row.formatIndex("GT");
                var chr=perChromosome.computeIfAbsent(row.chromosome(), k -> counts(input.samples.size()));
                for (int i=0;i<chr.length;i++) chr[i].observe(row.sampleValue(i,gt),alleles);
            }
            out.write("sample\tchromosome\thom_ref\theterozygous\thom_alt\tcalled_diploid\tmissing\tother_ploidy\theterozygosity\tscope\n");
            var total=counts(input.samples.size());
            for (var entry : perChromosome.entrySet()) for (int i=0;i<total.length;i++) {
                Counts c=entry.getValue()[i]; c.write(out,input.samples.get(i),entry.getKey(),"chromosome"); total[i].add(c);
            }
            for (int i=0;i<total.length;i++) total[i].write(out,input.samples.get(i),"ALL","all");
        }
        if (!sawReferenceOnly) warnings.add("The selected records contain no ALT=. reference-only rows. Heterozygosity uses only observed called diploid genotypes. For genome-wide estimates, verify the file includes invariant callable sites.");
        return Map.of("input_records",records,"included_records",included,"warnings",warnings);
    }
}
