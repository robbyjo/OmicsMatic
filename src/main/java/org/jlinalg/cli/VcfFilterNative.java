/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.variant.vcf.VCFHeaderVersion;
import htsjdk.variant.vcf.VCFInfoHeaderLine;
import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

final class VcfFilterNative {
    static final String HELP = """
            vcffilter filter --input FILE.vcf[.gz] (--filters FILE | --expression TEXT) --out NEW
                [--prefilter none|biallelic-snps] [--site true|false]
            Filter existing calls by QUAL, FILTER and declared INFO values. Supply one expression per
            nonblank line. Separate operators and operands with spaces; expressions are combined by AND.
            --prefilter biallelic-snps applies the released vcfsnps + vcfbiallelic length/comma rules.
            --site true retains whole rows only if every ALT passes. Use filter-original for partially
            retained multiallelic rows in allele mode. Genotype filters are outside the native operation.
            Outputs filtered.vcf (original data text) and summary.tsv. No implicit threshold or GT change.
            """;
    private static final String VCF_HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO";

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length < 2 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(Arrays.copyOfRange(args,1,args.length),Set.of("input","expression","filters","site","prefilter","out"));
            Path input = Path.of(required(opts,"input"));
            if (opts.containsKey("filters")==opts.containsKey("expression"))
                throw new IllegalArgumentException("Specify exactly one of --filters and --expression");
            String prefilter = opts.getOrDefault("prefilter","none");
            if (!Set.of("none","biallelic-snps").contains(prefilter)) throw new IllegalArgumentException("Unknown --prefilter");
            boolean site = bool(opts,"site",false);
            transaction(opts,"vcffilter-filter",(dir,m)->{
                List<String> expressions;
                if (opts.containsKey("filters")) {
                    Path p=Path.of(required(opts,"filters"));
                    m.put("filters_sha256",hash(p));
                    expressions=Files.readAllLines(p).stream().filter(line->!line.isBlank()).toList();
                } else expressions=List.of(required(opts,"expression"));
                if (expressions.isEmpty()) throw new IOException("The filters file has no predicates");
                m.put("input_sha256",hash(input));
                m.put("expressions",expressions);
                var tally=filter(input,dir.resolve("filtered.vcf"),expressions,site,prefilter.equals("biallelic-snps"));
                Files.writeString(dir.resolve("summary.tsv"),"input_records\tprefilter_rejected\tpredicate_rejected\tretained\n"
                        +tally.input+"\t"+tally.prefiltered+"\t"+tally.rejected+"\t"+tally.retained+"\n");
                if (tally.retained==0) {
                    String note="No records passed the selected expressions and prefilter. Check summary.tsv and INFO declarations.\n";
                    Files.writeString(dir.resolve("WARNINGS.md"),note);
                    err.print(note);
                }
            });
            out.println("Wrote filtered.vcf and summary.tsv to " + opts.get("out"));
            return 0;
        } catch (NoSuchFileException missing) {
            err.println("SKIP3. Restore required input " + missing.getFile());
            return 3;
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage());
            return 2;
        }
    }

    private static final class Counts { long input, prefiltered, rejected, retained; }

    private static Counts filter(Path input, Path output, List<String> expressions, boolean site,
                                 boolean snps) throws IOException {
        Counts counts=new Counts();
        try (BufferedReader reader=textReader(input); BufferedWriter writer=Files.newBufferedWriter(output)) {
            Map<String,VCFInfoHeaderLine> fields=new HashMap<>();
            String line;
            while ((line=reader.readLine())!=null && line.startsWith("##")) {
                if (line.startsWith("##INFO=")) {
                    var h=new VCFInfoHeaderLine(line.substring(7),VCFHeaderVersion.VCF4_2);
                    if (fields.putIfAbsent(h.getID(),h)!=null) throw new IOException("Repeated INFO declaration " + h.getID());
                }
                writer.write(line); writer.write('\n');
            }
            if (line==null || !(line.equals(VCF_HEADER) || line.startsWith(VCF_HEADER+"\tFORMAT\t")))
                throw new IOException("Expected a VCF column header");
            int expectedTabs=(int)line.chars().filter(c->c=='\t').count();
            writer.write(line); writer.write('\n');
            List<VcfFilterExpression> predicates=new ArrayList<>();
            for (String e:expressions) predicates.add(new VcfFilterExpression(e,fields));
            while ((line=reader.readLine())!=null) {
                counts.input++;
                // Keep sample payload opaque. Only parse fields required by a record INFO expression.
                String[] c=line.split("\t",9);
                if (c.length<8 || line.chars().filter(ch->ch=='\t').count()!=expectedTabs
                        || c[3].isEmpty() || c[4].isEmpty()) throw new IOException("Malformed VCF record " + counts.input);
                if (snps && (c[3].length()!=1 || c[4].length()!=1 || c[4].indexOf(',')>=0)) {
                    counts.prefiltered++;
                    continue;
                }
                String[] alts=c[4].split(",",-1);
                int passing=0;
                try {
                    var record=new VcfFilterExpression.Record(c[5],c[6],c[7]);
                    if (site) {
                        boolean passes=true;
                        // Stock whole-site mode applies each expression to every ALT before the next expression.
                        outer: for (VcfFilterExpression p:predicates) {
                            for (int a=0; a<alts.length; a++) if (!p.passes(record,a)) {
                                passes=false;
                                break outer;
                            }
                        }
                        if (passes) passing=alts.length;
                    } else {
                        for (int a=0; a<alts.length; a++) {
                            boolean accept=true;
                            for (VcfFilterExpression p:predicates) if (!p.passes(record,a)) { accept=false; break; }
                            if (accept) passing++;
                        }
                    }
                    if (passing>0 && passing<alts.length)
                        throw new IllegalArgumentException("Partial multiallelic rewriting requires filter-original; use --site true only for the whole-site rule");
                } catch (IllegalArgumentException ex) {
                    throw new IOException(c[0]+":"+c[1]+" "+ex.getMessage(),ex);
                }
                if (passing==0) counts.rejected++;
                else {
                    writer.write(line); writer.write('\n');
                    counts.retained++;
                }
            }
        }
        return counts;
    }
}
