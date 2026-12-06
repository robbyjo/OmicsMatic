/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import org.jlinalg.hic.ScHiClusterImputation;

/** Native single-cell cis contact-map imputation with scHiCluster 1.3.2 semantics. */
final class ScHiClusterCli {
    private ScHiClusterCli() { }
    private static final Set<String> KEYS=Set.of("input","out","chromosome","resolution","logscale","pad",
            "std","rp","tol","window-size","step-size","output-dist","min-cutoff");
    private static final String HELP="""
        schicluster impute --input FILE[::/group] --out NEW_DIR [--chromosome NAME]
            [--resolution BP] [--pad 1] [--std 1] [--rp 0.5] [--tol 0.01] [--logscale]
            [--window-size 500000000] [--step-size 10000000] [--output-dist 500000000] [--min-cutoff 0]

        Supply raw fixed-width Cooler counts, a .scool cell (::/cells/NAME), or an .mcool resolution.
        Each chromosome is processed independently. Resolution is inferred from the selected group.
        Windows, steps and output distances are in base pairs. Standard deviation is in bins. Pad truncates the Gaussian in standard deviations.
        Results include results/imputed.cool (float32 upper triangle), results/windows.tsv and results/summary.json.
        A missing input returns SKIP3. Invalid files and options return FAIL2. Use a new output directory.
        """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (Arrays.equals(args,new String[]{"--help"}) || Arrays.equals(args,new String[]{"impute","--help"})) {
            out.print(HELP);
            return 0;
        }
        try {
            if (args.length==0 || !args[0].equals("impute")) throw new IOException("Use schicluster impute.");
            var words=new ArrayList<String>();
            for (int i=1;i<args.length;i++) {
                words.add(args[i]);
                if (args[i].equals("--logscale") && (i+1==args.length || args[i+1].startsWith("--"))) words.add("true");
            }
            var opts=FollowupSupport.options(words.toArray(String[]::new),KEYS);
            int[] status={2};
            FollowupSupport.externalTransaction(Map.of("out",FollowupSupport.required(opts,"out")),"schicluster-impute",(dest,manifest)->{
                var warnings=new ArrayList<String>();
                Path work=Files.createTempDirectory(dest,".schicluster-");
                try {
                    compute(opts,work,manifest,warnings);
                    Files.move(work.resolve("results"),dest.resolve("results"));
                    status[0]=0;
                } catch (java.nio.file.NoSuchFileException missing) {
                    warnings.add("SKIP3. Supply a readable input Cooler file. "+missing.getMessage());
                    status[0]=3;
                } catch (IOException | RuntimeException failure) {
                    warnings.add("FAIL2. "+failure+" Check the selected Cooler group and parameters, then retry in a new output directory.");
                } finally {
                    PredictDbTraining.remove(work);
                }
                manifest.put("options",opts);
                manifest.put("analysis_status",status[0]==3?"skipped":status[0]==2?"failed":
                        warnings.isEmpty()?"completed":"completed-with-warnings");
                if (!warnings.isEmpty()) {
                    Files.write(dest.resolve("WARNINGS.md"),warnings);
                    warnings.forEach(err::println);
                }
            });
            if (status[0]==0) out.println("Wrote "+Path.of(opts.get("out"),"results","imputed.cool"));
            return status[0];
        } catch (Exception failure) {
            err.println("FAIL2. "+failure.getMessage()+" See schicluster --help and select a new output directory.");
            return 2;
        }
    }

    private static void compute(Map<String,String> opts,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String uri=FollowupSupport.required(opts,"input");
        String[] parts=uri.split("::",-1);
        if (parts.length>2 || parts[0].isBlank() || (parts.length==2 && !parts[1].startsWith("/")))
            throw new IOException("Use FILE or FILE::/group for --input.");
        String group=parts.length==2?parts[1]:"/";
        Path input=Path.of(parts[0]).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input) || !Files.isReadable(input))
            throw new java.nio.file.NoSuchFileException(input.toString());
        var initial=Files.readAttributes(input,BasicFileAttributes.class);
        manifest.put("input_sha256",Map.of("input",FollowupSupport.hash(input)));
        Path results=Files.createDirectory(work.resolve("results"));
        var summary=new LinkedHashMap<String,Object>();
        int capped=0;
        try (var hdf=new HdfFile(input.toFile())) {
            var cooler=new ScHiClusterCooler(hdf,group);
            int resolution=FollowupSupport.integer(opts,"resolution",cooler.resolution,1,Integer.MAX_VALUE);
            if (resolution!=cooler.resolution) throw new IOException("Requested resolution differs from Cooler bin-size "+cooler.resolution);
            var params=new ScHiClusterImputation.Options(resolution,FollowupSupport.bool(opts,"logscale",false),
                    FollowupSupport.number(opts,"pad",1),FollowupSupport.number(opts,"std",1),
                    FollowupSupport.number(opts,"rp",0.5),FollowupSupport.number(opts,"tol",0.01),
                    distance(opts,"window-size",500000000),distance(opts,"step-size",10000000),
                    distance(opts,"output-dist",500000000),FollowupSupport.number(opts,"min-cutoff",0));
            var selected=cooler.chromosomes.stream().filter(c->!opts.containsKey("chromosome") || c.name().equals(opts.get("chromosome"))).toList();
            if (selected.isEmpty()) throw new IOException("Chromosome is absent from the selected Cooler group: "+opts.get("chromosome"));
            var byChrom=new ArrayList<Map<String,Object>>();
            try (var writer=new ScHiClusterCoolerWriter(work.resolve("pixels.bin"),selected);
                 var diagnostics=Files.newBufferedWriter(results.resolve("windows.tsv"))) {
                FollowupSupport.row(diagnostics,new String[]{"chromosome","start_bin","size_bins","iterations","final_delta","converged"});
                for (var chromosome:selected) {
                    var cis=cooler.cis(chromosome);
                    var result=ScHiClusterImputation.impute(chromosome.bins(),cis.rows(),cis.columns(),cis.counts(),cooler.symmetricUpper,params);
                    writer.append(chromosome,result);
                    for (var w:result.windows()) {
                        if (!w.converged()) capped++;
                        FollowupSupport.row(diagnostics,new String[]{chromosome.name(),Integer.toString(w.start()),Integer.toString(w.size()),
                                Integer.toString(w.iterations()),Double.isFinite(w.delta())?Double.toString(w.delta()):"NA",Boolean.toString(w.converged())});
                    }
                    byChrom.add(Map.of("chromosome",chromosome.name(),"bins",chromosome.bins(),"input_cis_pixels",cis.rows().length,
                            "output_pixels",result.values().length,"windows",result.windows().size()));
                }
                writer.finish(results.resolve("imputed.cool"),resolution,cooler.assembly);
                summary.put("output_pixels",writer.pixels());
            }
            summary.put("chromosomes",byChrom);
            summary.put("input_group",group);
            summary.put("input_storage_mode",cooler.symmetricUpper?"symmetric-upper":"square");
            summary.put("parameters",Map.of("resolution",resolution,"logscale",params.logscale(),"pad",params.pad(),"std",params.std(),
                    "rp",params.rp(),"tol",params.tol(),"window_size_bp",params.windowSize(),"step_size_bp",params.stepSize(),
                    "output_dist_bp",params.outputDist(),"min_cutoff",params.minCutoff()));
        }
        var end=Files.readAttributes(input,BasicFileAttributes.class);
        if (initial.size()!=end.size() || !initial.lastModifiedTime().equals(end.lastModifiedTime()) || !Objects.equals(initial.fileKey(),end.fileKey()))
            throw new IOException("Input changed during imputation.");
        if (capped>0) warnings.add("WARNING. "+capped+" window(s) reached the scHiCluster 30-iteration limit before tolerance. The Cooler contains the last iterate. Inspect results/windows.tsv before interpretation.");
        summary.put("windows_at_limit_without_convergence",capped);
        summary.put("source_method","scHiCluster 1.3.2 impute_chromosome");
        Files.writeString(results.resolve("summary.json"),RegenieRuntime.json(summary)+"\n");
    }

    private static long distance(Map<String,String> opts,String name,long fallback) {
        return Long.parseLong(opts.getOrDefault(name,Long.toString(fallback)));
    }
}
