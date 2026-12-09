/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.Instant;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.Set;

final class AngsdXEstimate {
    static final String HELP="""
            angsd estimate --counts SAMPLE.icnts.gz --hapmap HapMapChrX.gz --out NEW
                Estimates nuclear DNA contamination on the male human X chromosome from a single sample.
                Supply ANGSD counts and a matching reference build and population. The HapMap position
                column follows the original estimator's coordinate convention (binary position minus one).
                --start 5000000 --end 154900000 --min-maf 0.05 --min-depth 2 --max-depth 200
                --skip-transitions false --seed 0 --threads 2 --max-jackknife -1 --skip-method1-ml false
                --write-counts true emits nine raw count rows per informative window. The default is false.
                Seed 0 uses the current Unix second. A nonzero seed reproduces POSIX drand48 sampling.
                results.tsv gives both method-of-moments and maximum-likelihood estimates as fractions,
                with site-jackknife standard errors. sites.tsv gives the contributors to both methods.
                A nonnegative --max-jackknife limits only the ML replicates; -1 selects every site.
            """;
    private AngsdXEstimate() {}

    static int run(String[] args,PrintStream out,PrintStream err) {
        try {
            var opts=FollowupSupport.options(args,Set.of("counts","hapmap","out","start","end","min-maf","min-depth",
                    "max-depth","skip-transitions","seed","threads","max-jackknife","write-counts","skip-method1-ml"));
            return VariantScoreAnalysis.execute("ANGSD","estimate",opts,out,err,(dir,manifest,warnings)->{
                Path counts=input(opts,"counts"), panel=input(opts,"hapmap");
                var cfg=new AngsdXInput.Filters(FollowupSupport.integer(opts,"start",5_000_000,0,Integer.MAX_VALUE),
                        FollowupSupport.integer(opts,"end",154_900_000,0,Integer.MAX_VALUE),FollowupSupport.number(opts,"min-maf",0.05),
                        FollowupSupport.integer(opts,"min-depth",2,1,Integer.MAX_VALUE),
                        FollowupSupport.integer(opts,"max-depth",AngsdLogBinomial.VERIFIED_DEFAULT_DEPTH,1,Integer.MAX_VALUE),FollowupSupport.bool(opts,"skip-transitions",false));
                int jack=FollowupSupport.integer(opts,"max-jackknife",-1,-1,Integer.MAX_VALUE);
                int threads=FollowupSupport.integer(opts,"threads",2,1,1024);
                boolean skipFirstMl=FollowupSupport.bool(opts,"skip-method1-ml",false);
                long requested=Long.parseLong(opts.getOrDefault("seed","0"));
                long seed=requested==0 ? Instant.now().getEpochSecond() : requested;
                String countHash=FollowupSupport.hash(counts), panelHash=FollowupSupport.hash(panel);
                var markers=AngsdXInput.panel(panel,cfg);
                AngsdXInput.Data data;
                try (var trace=FollowupSupport.bool(opts,"write-counts",false)
                        ? VariantScoreAnalysis.output(dir,"selected-counts.tsv","position","offset","A","C","G","T") : null) {
                    data=AngsdXInput.read(counts,markers,cfg,seed,trace);
                }
                if (!countHash.equals(FollowupSupport.hash(counts)) || !panelHash.equals(FollowupSupport.hash(panel)))
                    throw new IOException("Input changed while reading ANGSD counts or HapMap panel. Retry with stable files");
                try (var table=VariantScoreAnalysis.output(dir,"sites.tsv","hapmap_position","major_base","snp_depth",
                        "snp_nonmajor","flank_depth","flank_nonmajor","sampled_snp_nonmajor","sampled_flank_nonmajor","nonmajor_frequency")) {
                    for (var s:data.sites()) table.printRecord(s.position(),"ACGT".charAt(s.major()),s.depth(),s.errors(),
                            s.flankDepth(),s.flankErrors(),s.sampledError(),s.sampledFlankErrors(),s.nonMajorFrequency());
                }
                var fit=AngsdXModel.fit(data.sites(),jack,threads,skipFirstMl);
                try (var table=VariantScoreAnalysis.output(dir,"results.tsv","method","likelihood","MoM","SE_MoM","ML","SE_ML")) {
                    for (var row:fit.estimates()) table.printRecord(row.method(),row.likelihood(),row.moments(),
                            row.momentsSe(),row.ml(),row.mlSe());
                }
                if (data.sites().isEmpty()) warnings.add("No informative nine-position windows. No contamination estimate is available. Check chromosome, build, panel overlap, covered flanks and depth settings.");
                else if (data.sites().size()==1) warnings.add("Only one informative window. Leave-one-site-out uncertainty cannot be estimated. Use additional independent covered sites.");
                if (fit.estimates().stream().anyMatch(r->r.moments()<0 || r.moments()>1 || r.ml()>1 ||
                        r.ml()<0 && r.ml()!=-1)) warnings.add("The original unbounded estimator produced a fraction outside [0,1]. Inspect coverage, mismatch counts and the selected population panel before interpreting it.");
                if (jack==0 || skipFirstMl)
                    warnings.add("A requested skipped estimate or ML jackknife is marked -1 using the source reporting convention.");
                if (!skipFirstMl
                        && data.sites().stream().anyMatch(s -> s.depth() > AngsdLogBinomial.VERIFIED_DEFAULT_DEPTH))
                    warnings.add("Some retained SNP depths exceed 200. At higher read depths the native log-binomial can round differently from ANGSD on Linux. Use angsd original to check source-sensitive Method 1 ML estimates and jackknife errors.");
                var meta=new LinkedHashMap<String,Object>();
                meta.put("counts_sha256",countHash);meta.put("panel_sha256",panelHash);meta.put("seed",seed);
                meta.put("eligible_panel_sites",data.panelSize());meta.put("raw_count_rows",data.countRows());
                meta.put("depth_passing_rows",data.depthPassing());meta.put("informative_windows",data.sites().size());
                meta.put("flanking_mismatch_rate",Double.toString(fit.flankRate()));meta.put("snp_mismatch_rate",Double.toString(fit.snpRate()));
                meta.put("ml_jackknife_sites",fit.mlReplicates());meta.put("hapmap_coordinates","icnts_position_minus_one");
                meta.put("result_status",data.sites().isEmpty() ? "no-informative-windows" : "estimated");
                manifest.put("estimation",meta);
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See angsd estimate --help.");return 2;
        }
    }

    private static Path input(Map<String,String> opts,String key) throws IOException {
        Path p=Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Missing --"+key+" file "+p+". Restore the matching sample or panel, then rerun in a new output directory");
        return p;
    }
}
