/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class ExpansionHunterCli {
    static final String HELP = """
            expansionhunter review-genotypes (--json FILE | --json-list PATHS | --vcf FILE) --out NEW
                Review repeat alleles and small variants from original v5 results. PATHS lists one JSON path per line.
                Writes repeats.tsv, histograms.tsv, small-variants.tsv and summary.tsv.
            expansionhunter small-genotype --input TSV --out NEW
                Required named columns: ploidy, coverage, read_length, ref_reads, alt_reads.
                Optional columns: subtype, left_spanning, right_spanning, error_rate, lr_threshold, min_coverage, min_spanning.
                Estimates neighboring small-variant genotypes and allele-presence evidence using the v5 model.
            expansionhunter repeat-spectrum --input TSV --out NEW [--denominator N]
                Required columns: variation, count, reported_percent, length, ggt, gac, agt, cgc.
                Count is the number of alleles in a published class; motif columns are copies per allele.
            """ + ExpansionHunterOriginal.HELP;
    private ExpansionHunterCli() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Set.of("help","-h","--help").contains(args[0])) {out.print(HELP);return 0;}
        String op=args[0];
        String[] rest=Arrays.copyOfRange(args,1,args.length);
        if (op.equals("original-genotype")) return ExpansionHunterOriginal.run(op,rest,out,err);
        try {
            Set<String> keys=switch(op) {
                case "review-genotypes" -> Set.of("json","json-list","vcf","out");
                case "small-genotype" -> Set.of("input","out");
                case "repeat-spectrum" -> Set.of("input","out","denominator");
                default -> throw new IllegalArgumentException("Unknown ExpansionHunter operation "+op);
            };
            Map<String,String> opt=FollowupSupport.options(rest,keys);
            return VariantScoreAnalysis.execute("expansionhunter",op,opt,out,err,(work,manifest,warnings)->{
                switch(op) {
                    case "review-genotypes" -> ExpansionHunterReview.run(opt,work,manifest,warnings);
                    case "small-genotype" -> ExpansionHunterSmall.run(opt,work,manifest,warnings);
                    case "repeat-spectrum" -> ExpansionHunterSpectrum.run(opt,work,manifest,warnings);
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See expansionhunter --help.");return 2;
        }
    }
    static Path input(Map<String,String> opt,String key,Map<String,Object> manifest) throws IOException {
        Path path=Path.of(FollowupSupport.required(opt,key));manifest.put(key+"_sha256",FollowupSupport.hash(path));return path;
    }
    static void write(BufferedWriter out,Object... values) throws IOException {
        StringJoiner s=new StringJoiner("\t");
        for (Object v:values) s.add(v==null?".":v.toString());
        out.write(s.toString());out.write('\n');
    }
    static List<String> header(String line,String... required) throws IOException {
        if (line==null) throw new IOException("Missing TSV header");
        List<String> names=Arrays.asList(line.split("\t",-1));
        if (new HashSet<>(names).size()!=names.size() || !names.containsAll(Arrays.asList(required)))
            throw new IOException("Expected unique columns including "+String.join(", ",required));
        return names;
    }
    static long count(String value,String field) throws IOException {
        try { long n=Long.parseLong(value); if(n>=0) return n; }
        catch(NumberFormatException ignored) { }
        throw new IOException("Expected a nonnegative integer for "+field+", received "+value);
    }
}
