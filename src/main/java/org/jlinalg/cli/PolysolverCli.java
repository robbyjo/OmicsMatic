/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.options;
import static org.jlinalg.cli.FollowupSupport.required;

/** Human class I HLA statistics for labelled allele alignments and exported evidence. */
final class PolysolverCli {
    private PolysolverCli() {}

    private static final String HELP="""
            polysolver type --alignments allele-pairs.sam --frequencies HLA_FREQ.txt
              [--population Unknown|Asian|Black|Caucasian] [--inserts insert-metrics.txt] --out NEW
            polysolver select --pooled pooled.hla.txt --normal normal.hla.txt --out NEW
            polysolver benchmark --input genotypes.tsv --out NEW
            polysolver filter --input call_stats.tsv --out NEW
            Native numerical operations from the POLYSOLVER publication. Use prepared human HLA data.
            type needs adjacent mates per candidate and complete allele-specific SAM/BAM alignments.
            No read retrieval, realignment, variant calling or generation of annotations.
            Research use only. Inspect WARNINGS.md, analysis-status.json and docs/literature/polysolver.md.
            SKIP3 restore prerequisites. FAIL2 fix inputs. NO_RESULT review missing or conflicting evidence.
            """;

    private static Pin pinned(Map<String,String> options,String key,Map<String,Object> meta) throws IOException {
        var entry=input(options,key);
        meta.put(key+"_sha256",entry.sha256());
        return entry;
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode=args[0];
            var opts=options(Arrays.copyOfRange(args,1,args.length),switch(mode) {
                case "type" -> Set.of("alignments","frequencies","population","inserts","out");
                case "select" -> Set.of("pooled","normal","out");
                case "benchmark","filter" -> Set.of("input","out");
                default -> throw new IOException("Choose type, select, benchmark or filter");
            });
            return VariantScoreAnalysis.execute("polysolver",mode,Map.of("out",required(opts,"out")),out,err,
                    (dir,meta,warnings)->{
                warnings.add("Research only. Keep individual results private. Read retrieval, realignment, "
                        +"variant calling, new annotations and clinical interpretation are skipped.");
                if (mode.equals("type")) {
                    Pin reads=pinned(opts,"alignments",meta),prior=pinned(opts,"frequencies",meta);
                    Pin histogram=opts.containsKey("inserts")?pinned(opts,"inserts",meta):null;
                    String population=opts.getOrDefault("population","Unknown");
                    new PolysolverModel(population).type(reads.path(),prior.path(),
                            histogram==null?null:histogram.path(),dir,meta,warnings);
                    reads.check();
                    prior.check();
                    if (histogram!=null) histogram.check();
                } else if (mode.equals("select")) {
                    Pin pooled=pinned(opts,"pooled",meta),normal=pinned(opts,"normal",meta);
                    PolysolverSelection.run(pooled.path(),normal.path(),dir,meta,warnings);
                    pooled.check();
                    normal.check();
                } else {
                    Pin source=pinned(opts,"input",meta);
                    if (mode.equals("benchmark")) PolysolverBenchmark.run(source.path(),dir,meta,warnings);
                    else PolysolverFilter.run(source.path(),dir,meta,warnings);
                    source.check();
                }
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See polysolver --help. Use a new output directory.");
            return 2;
        }
    }
}
