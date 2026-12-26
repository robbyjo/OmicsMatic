/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.AnalysisFileSupport.Pin;
import static org.jlinalg.cli.GatkCopyTable.Segment;

/** Original exome segmentation with a native, auditable copy-ratio calling step. */
final class GatkCopyNumber {
    private GatkCopyNumber() {}
    static final String HELP="""
        gatk-tools --method denoise-read-counts --input COUNTS.tsv|COUNTS.hdf5 --out NEW
          [--annotated-intervals GC.tsv] [--count-panel PON.hdf5] [--number-of-eigensamples N]
          Native Java. A panel supplies its own GC settings. With no panel only standardization runs.
          Check normalization.tsv, intervals.tsv and WARNINGS.md. See docs/literature/gatk-denoise.md.
        gatk-tools --method model-segments --ratios DENOISED.tsv [--tumor-counts T.tsv [--normal-counts N.tsv]]
          --gatk OFFICIAL_LOCAL.jar [--gatk-version 4.7.0.0|4.1.9.0 --java JAVA --memory-mb 2048 --timeout 3600] --out NEW
        gatk-tools --method call-copy-ratio-segments --input SAMPLE.cr.seg --out NEW   (native Java)
          The two commands above accept --lower 0.9 --upper 1.1 --outlier-z 2 --calling-z 2.
        gatk-tools --method genotype-hets --tumor-counts T.tsv [--normal-counts N.tsv] [--ratios DENOISED.tsv]
          [--gatk-version 4.7.0.0|4.1.9.0] [--minimum-total-allele-count-case 0]
          [--minimum-total-allele-count-normal 30] [--genotyping-base-error-rate 0.05]
          [--genotyping-homozygous-log-ratio-threshold -10] --out NEW   (native Java)
          Read site-review.tsv and site-summary.tsv. No LOH calls. See docs/literature/gatk-hets.md.
          Use original uncompressed GATK tables with SAM headers. Pair count sites by reference and position.
          Read WARNINGS.md and regions.tsv. A 0 from an undefined baseline is uninformative.
          Allelic imbalance alone does not establish LOH. See docs/literature/gatk-copy-number.md.
          SKIP3 restore prerequisites. FAIL2 check inputs and runtime. Retry with a fresh output directory.

        """;
    static final Map<String,Set<String>> OPTIONS=Map.of(
            "denoise-read-counts",GatkDenoise.OPTIONS,
            "plot-modeled-segments",GatkSegmentPlot.OPTIONS,
            "genotype-hets",GatkHets.OPTIONS,
            "model-segments",Set.of("ratios","tumor-counts","normal-counts","gatk","gatk-version","java","memory-mb","timeout"),
            "call-copy-ratio-segments",Set.of("input"));
    static final Set<String> BOTH=Set.of("method","out","lower","upper","outlier-z","calling-z");

    static int run(String method,Map<String,String> o,PrintStream out,PrintStream err) {
        return VariantScoreAnalysis.execute("gatk-tools",method,o,out,err,(dir,m,w)->{
            Map<String,Pin> files=new LinkedHashMap<>();
            if (method.equals("denoise-read-counts")) {
                for (String k:o.keySet()) if (!GatkDenoise.OPTIONS.contains(k))
                    throw new IOException("--"+k+" does not apply to "+method);
                Path counts=pin(o,"input",files);
                Path panel=o.containsKey("count-panel") ? pin(o,"count-panel",files) : null;
                Path gc=o.containsKey("annotated-intervals") ? pin(o,"annotated-intervals",files) : null;
                GatkDenoise.run(o,dir,counts,panel,gc,m,w);
                checkInputs(files,m);
                return;
            }
            if (method.equals("plot-modeled-segments")) {
                for (String k:o.keySet()) if (!GatkSegmentPlot.OPTIONS.contains(k))
                    throw new IOException("--"+k+" does not apply to "+method);
                Path segments=pin(o,"segments",files);
                Path ratios=o.containsKey("ratios") ? pin(o,"ratios",files) : null;
                Path hets=o.containsKey("hets") ? pin(o,"hets",files) : null;
                Path dictionary=o.containsKey("sequence-dictionary") ? pin(o,"sequence-dictionary",files) : null;
                GatkSegmentPlot.plot(o,dir,segments,ratios,hets,dictionary,m,w);
                checkInputs(files,m);
                return;
            }
            if (method.equals("genotype-hets")) {
                for (String k:o.keySet()) if (!GatkHets.OPTIONS.contains(k))
                    throw new IOException("--"+k+" does not apply to "+method);
                Path tumor=pin(o,"tumor-counts",files);
                Path normal=o.containsKey("normal-counts") ? pin(o,"normal-counts",files) : null;
                Path ratios=o.containsKey("ratios") ? pin(o,"ratios",files) : null;
                GatkHets.select(o,dir,tumor,normal,ratios,m,w,false);
                checkInputs(files,m);
                return;
            }
            for (String k:o.keySet()) if (!BOTH.contains(k) && !OPTIONS.get(method).contains(k))
                throw new IOException("--"+k+" does not apply to "+method);
            double lower=number(o,"lower",.9), upper=number(o,"upper",1.1);
            double outlier=number(o,"outlier-z",2), calling=number(o,"calling-z",2);
            if (!(0<=lower && lower<upper && outlier>0 && calling>0))
                throw new IOException("Require 0 <= lower < upper and positive Z thresholds");
            Path segments, model=null;
            GatkCopyTable.Summary input=null;
            if (method.equals("model-segments")) {
                if (o.containsKey("normal-counts") && !o.containsKey("tumor-counts"))
                    throw new IOException("--normal-counts requires --tumor-counts");
                Path ratios=pin(o,"ratios",files);
                Path tumor=o.containsKey("tumor-counts") ? pin(o,"tumor-counts",files) : null;
                Path normal=o.containsKey("normal-counts") ? pin(o,"normal-counts",files) : null;
                input=GatkCopyTable.validate(ratios,tumor,normal,w,m);
                if (normal==null) w.add(tumor==null ? "Copy ratios only. No allele-fraction evidence was supplied."
                        : "No matched normal. Tumor-only genotyping can miss constitutional heterozygous sites.");
                model(o,dir,files,m,ratios,tumor,normal);
                if (tumor!=null) GatkHets.select(o,dir,tumor,normal,ratios,m,w,true);
                segments=dir.resolve("sample.cr.seg");
                model=dir.resolve("sample.modelFinal.seg");
                if (!Files.isRegularFile(segments) || !Files.isRegularFile(model))
                    throw new IOException("ModelSegments did not produce both required segment tables");
            } else segments=pin(o,"input",files);
            var metadata=new ArrayList<String>();
            var data=GatkCopyTable.segments(segments,model,input,metadata);
            int[] lengths=data.stream().mapToInt(s->s.end()-s.start()+1).toArray();
            double[] log2=data.stream().mapToDouble(Segment::mean).toArray();
            var result=GatkSegmentCaller.call(lengths,log2,lower,upper,outlier,calling);
            m.put("caller","Java copy-ratio calling using inclusive genomic lengths");
            m.put("segments",data.size());
            m.put("lower",lower);
            m.put("upper",upper);
            m.put("outlier_z",outlier);
            m.put("calling_z",calling);
            checkInputs(files,m);
            write(dir,data,metadata,result,m,w);
        });
    }

    private static void checkInputs(Map<String,Pin> files,Map<String,Object> m) throws IOException {
        for (var e:files.entrySet()) {
            e.getValue().check();
            m.put(e.getKey()+"_sha256",e.getValue().sha256());
        }
    }

    private static Path pin(Map<String,String> o,String key,Map<String,Pin> files) throws IOException {
        Pin input=AnalysisFileSupport.input(o,key);
        files.put(key,input);
        return input.path();
    }

    private static void model(Map<String,String> o,Path dir,Map<String,Pin> files,Map<String,Object> m,
                              Path ratios,Path tumor,Path normal) throws Exception {
        String version=o.getOrDefault("gatk-version","4.7.0.0");
        if (!Set.of("4.7.0.0","4.1.9.0").contains(version))
            throw new IOException("Choose GATK 4.1.9.0 or 4.7.0.0 for ModelSegments");
        int timeout=integer(o,"timeout",3600,1,86400), memory=integer(o,"memory-mb",2048,256,65536);
        String restore="Supply --gatk with the official "+version+" local JAR and --java with a compatible Java executable";
        if (!o.containsKey("gatk")) throw new VariantScoreAnalysis.Unavailable(restore);
        Path jar=pin(o,"gatk",files);
        if (!files.get("gatk").sha256().equals(GatkCohortOperations.JARS.get(version)))
            throw new VariantScoreAnalysis.Unavailable("Unrecognized GATK digest. "+restore);
        String java=executable(o.getOrDefault("java",Path.of(System.getProperty("java.home"),"bin",
                System.getProperty("os.name").startsWith("Windows")?"java.exe":"java").toString()));
        var temp=Files.createDirectory(dir.resolve("tmp"));
        var cmd=new ArrayList<>(List.of(java,"-Xmx"+memory+"m","-XX:ActiveProcessorCount=2",
                "-Djava.io.tmpdir="+temp,"-jar",jar.toString()));
        var probe=new ArrayList<>(cmd);
        probe.add("--version");
        try {
            if (GatkToolsCli.execute(probe,dir,"version",60,m)!=0 ||
                    !Files.readString(dir.resolve("version.log")).contains("The Genome Analysis Toolkit (GATK) v"+version))
                throw new IOException("Version check failed");
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable(restore+". "+e.getMessage());
        }
        m.put("gatk_version",version);
        cmd.addAll(List.of("ModelSegments","--denoised-copy-ratios",ratios.toString(),
                "--output",dir.toString(),"--output-prefix","sample"));
        if (tumor!=null) cmd.addAll(List.of("--allelic-counts",tumor.toString()));
        if (normal!=null) cmd.addAll(List.of("--normal-allelic-counts",normal.toString()));
        int exit=GatkToolsCli.execute(cmd,dir,"model",timeout,m);
        if (exit!=0) {
            var log=Files.readAllLines(dir.resolve("model.log"));
            String detail=log.stream().filter(s->s.contains("ERROR") || s.contains("Exception"))
                    .findFirst().orElse("Check count coverage, Java compatibility and available memory");
            throw new IOException("ModelSegments failed with exit "+exit+". "+detail);
        }
        removeTree(temp);
    }

    private static void write(Path dir,List<Segment> rows,List<String> metadata,GatkSegmentCaller.Result fit,
                              Map<String,Object> manifest,List<String> warnings) throws IOException {
        boolean undefined=!Double.isFinite(fit.mean()) || !Double.isFinite(fit.sd());
        String status=undefined ? "UNDEFINED_BASELINE" : fit.sd()==0 ? "ZERO_SPREAD" : "OK";
        if (undefined) warnings.add("UNDEFINED_BASELINE. Too few neutral segments for a finite weighted SD. "+
                "The original caller returns 0 in this situation. Do not treat it as evidence for neutrality. "+
                "Check panel normalization, interval coverage and the neutral range.");
        else if (fit.sd()==0) warnings.add("ZERO_SPREAD. The retained neutral segments have no variation. "+
                "Calls use a zero-width threshold. Review the input scale and coverage.");
        Files.writeString(dir.resolve("statistics.tsv"),
                "initial_count\tinitial_mean\tinitial_sd\tretained_count\tmean\tsd\tstatus\n"+
                fit.initialCount()+"\t"+fit.initialMean()+"\t"+fit.initialSd()+"\t"+fit.retainedCount()+"\t"+
                fit.mean()+"\t"+fit.sd()+"\t"+status+"\n");
        String sample=metadata.stream().filter(t->t.startsWith("@RG\t")).flatMap(t->Arrays.stream(t.split("\t")))
                .filter(t->t.startsWith("SM:")).findFirst().orElseThrow().substring(3);
        int empty=0, noAlleles=0;
        try (var calls=Files.newBufferedWriter(dir.resolve("calls.seg"));
             var igv=Files.newBufferedWriter(dir.resolve("calls.igv.seg"));
             var review=Files.newBufferedWriter(dir.resolve("regions.tsv"))) {
            for (String s:metadata) calls.write(s+"\n");
            calls.write(GatkCopyTable.SEGMENTS+"\tCALL\n");
            igv.write("Sample\tChromosome\tStart\tEnd\tNum_Probes\tCall\tSegment_Mean\n");
            review.write("contig\tstart\tend\tcopy_ratio_points\tmean_log2_ratio\tgatk_call\tcall_status\tallele_points"
                    +"\tlog2_q10\tlog2_q50\tlog2_q90\tminor_fraction_q10\tminor_fraction_q50\tminor_fraction_q90\tallele_status\n");
            for (int i=0;i<rows.size();i++) {
                var r=rows.get(i);
                var line=r.contig()+"\t"+r.start()+"\t"+r.end()+"\t"+r.points();
                String call=fit.calls()[i], mean=String.format(Locale.ROOT,"%.6f",r.mean());
                calls.write(line+"\t"+mean+"\t"+call+"\n");
                igv.write(sample+"\t"+line+"\t"+call+"\t"+mean+"\n");
                if (r.points()==0) ++empty;
                review.write(line+"\t"+r.mean()+"\t"+call+"\t"+(r.points()==0 ? "NO_COPY_POINTS" : status));
                String[] model=r.model();
                if (model==null) review.write("\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNOT_MODELED\n");
                else {
                    boolean missing=Integer.parseInt(model[4])==0;
                    if (missing) ++noAlleles;
                    for (int k=4;k<=10;k++) review.write("\t"+model[k]);
                    review.write(missing ? "\tNO_ALLELE_POINTS\n" : "\tMEASURED\n");
                }
            }
        }
        manifest.put("baseline_status",status);
        manifest.put("without_copy_points",empty);
        manifest.put("model_segments_without_alleles",noAlleles);
        if (empty>0) warnings.add(empty+" segments have no copy measurements. Ignore their zero calls.");
        if (noAlleles>0) warnings.add(noAlleles+" segments lack modeled allele measurements. Leave their fractions missing.");
        warnings.add("Inspect regions.tsv and statistics.tsv. The calls describe relative copy ratio. "+
                "Check the matched normal, purity and ploidy before interpretation. No absolute copy number or LOH call is made.");
    }
}
