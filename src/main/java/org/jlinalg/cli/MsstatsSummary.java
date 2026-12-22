/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Label-free, single-fraction dataProcess(TMP, censoredInt="NA", MBimpute=TRUE). */
final class MsstatsSummary {
    private final MsstatsDdaData data;
    private final double cutoff;
    private int reported, excluded, imputed, highMissing;

    private MsstatsSummary(MsstatsDdaData data,double cutoff) {
        this.data=data;
        this.cutoff=cutoff;
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        try {
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("features","normalization","out"));
            return VariantScoreAnalysis.execute("msstats","summarize-native",opts,out,err,(dir,manifest,warnings)->{
                var pin=AnalysisFileSupport.input(opts,"features");
                String method=opts.getOrDefault("normalization","equalizeMedians");
                manifest.put("features_sha256",pin.sha256());
                summarize(pin.path(),method,Files.createDirectory(dir.resolve("results")),manifest,warnings,false);
                pin.check();
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". Check msstats --help.");
            return 2;
        }
    }

    static MsstatsDdaData summarize(Path file,String method,Path dir,Map<String,Object> manifest,
                                    List<String> warnings,boolean expanded) throws IOException {
        var input=new MsstatsDdaData(file,warnings);
        var summary=new MsstatsSummary(input,input.normalize(method));
        manifest.put("normalization",method);
        manifest.put("source_rows",input.sourceRows);
        manifest.put("retained_features",input.features.size());
        manifest.put("excluded_features",input.dropped);
        manifest.put("censoring_cutoff",summary.cutoff);
        summary.write(dir,manifest,warnings,expanded);
        return input;
    }

    private static Object value(double x) {
        return Double.isNaN(x) ? "NA" : x;
    }

    private void write(Path dir,Map<String,Object> manifest,List<String> warnings,boolean expanded) throws IOException {
        try (var runs=output(dir,"protein-runs.tsv","RUN","Protein","LogIntensities","originalRUN",
                    "GROUP","SUBJECT","TotalGroupMeasurements","NumMeasuredFeature","MissingPercentage",
                    "more50missing","NumImputedFeature");
             var features=output(dir,"processed-features.tsv",expanded
                    ? new String[]{"PROTEIN","PEPTIDE","TRANSITION","FEATURE","LABEL","GROUP","RUN","SUBJECT",
                            "FRACTION","originalRUN","censored","INTENSITY","ABUNDANCE","newABUNDANCE","predicted"}
                    : new String[]{"PROTEIN","FEATURE","RUN","originalRUN","censored","INTENSITY",
                            "ABUNDANCE","newABUNDANCE","predicted"});
             var fits=output(dir,"summaries.tsv","Protein","features","eligible","runs","imputed",
                    "aft_scale","aft_iterations","status")) {
            for (int first=0,last;first<data.features.size();first=last) {
                String protein=data.features.get(first).protein();
                last=first+1;
                while (last<data.features.size() && data.features.get(last).protein().equals(protein)) last++;
                try {
                    protein(protein,first,last-first,runs,features,fits,expanded);
                } catch (IOException e) {
                    throw new IOException("Protein "+protein+". "+e.getMessage(),e);
                }
            }
        }
        if (reported==0) throw new IOException("No protein summaries. Check censoring, missingness and feature IDs");
        manifest.put("protein_run_rows",reported);
        manifest.put("omitted_protein_runs",excluded);
        manifest.put("imputed_cells",imputed);
        manifest.put("runs_at_least_half_missing",highMissing);
        if (excluded>0) warnings.add("Omitted "+excluded+" protein-run summaries without usable measurements. "
                +"Inspect summaries.tsv and processed-features.tsv. Do not replace them with zero.");
        if (highMissing>0) warnings.add(highMissing+" retained protein-run summaries have at least 50% missing measurements. "
                +"Check more50missing before comparing groups.");
        if (imputed>0) warnings.add("Estimated "+imputed+" missing or low features by censored Gaussian regression. "
                +"Inspect predicted values separately from measured intensities.");
    }

    private void protein(String protein,int start,int nf,VariantScoreAnalysis.TableWriter runs,
                         VariantScoreAnalysis.TableWriter features,VariantScoreAnalysis.TableWriter fits,boolean expanded)
            throws IOException {
        int nr=data.runs.size();
        int[] fr=new int[nf], rr=new int[nr], measured=new int[nr];
        double[] min=new double[nf];
        Arrays.fill(min,Double.POSITIVE_INFINITY);
        for (int f=0;f<nf;f++) {
            int count=0;
            for (int r=0;r<nr;r++) {
                double v=data.log[r][start+f];
                if (v>=cutoff) {
                    count++;
                    min[f]=Math.min(min[f],v);
                }
            }
            if (count>1) for (int r=0;r<nr;r++)
                if (data.log[r][start+f]>=cutoff) measured[r]++;
            fr[f]=count;
        }
        int cols=0, rows=0;
        for (int f=0;f<nf;f++) fr[f]=fr[f]>1 ? cols++ : -1;
        for (int r=0;r<nr;r++) rr[r]=measured[r]>0 ? rows++ : -1;
        double[][] matrix=new double[rows][cols];
        boolean[][] censored=new boolean[rows][cols];
        int missing=0;
        for (int r=0;r<nr;r++) if (rr[r]>=0) for (int f=0;f<nf;f++) if (fr[f]>=0) {
            double v=data.log[r][start+f];
            if (!(v>=cutoff)) {
                censored[rr[r]][fr[f]]=true;
                missing++;
                v=.99*min[f];
            }
            matrix[rr[r]][fr[f]]=v;
        }
        MsstatsAft.Fit fit=missing==0 ? null : MsstatsAft.impute(matrix,censored,expanded);
        boolean any=false;
        for (int r=0;r<nr;r++) for (int f=0;f<nf;f++) {
            double v=data.log[r][start+f];
            boolean low=!(v>=cutoff);
            double filled=fr[f]>=0 && rr[r]>=0 ? matrix[rr[r]][fr[f]] : Double.NaN;
            if (Double.isFinite(filled) && filled!=0) any=true;
            var feature=data.features.get(start+f);
            var run=data.runs.get(r);
            if (expanded) features.printRecord(protein,feature.peptide(),feature.transition(),feature.id(),"L",
                    run.group(),r+1,run.subject(),data.fraction,run.id(),low ? "TRUE" : "FALSE",
                    value(data.intensity[r][start+f]),value(v),value(filled),low ? value(filled) : "NA");
            else features.printRecord(protein,feature.id(),r+1,run.id(),
                    low ? "TRUE" : "FALSE",value(data.intensity[r][start+f]),value(v),value(filled),
                    low ? value(filled) : "NA");
        }
        fits.printRecord(protein,nf,cols,any ? rows : 0,missing,fit==null ? "NA" : fit.scale(),
                fit==null ? 0 : fit.iterations(),fit!=null && !fit.converged() ? "AFT_ITERATION_LIMIT"
                        : any ? "OK" : "NO_USABLE_ABUNDANCE");
        imputed+=missing;
        excluded+=nr-(any ? rows : 0);
        if (!any) return;
        double[] estimates=MsstatsPolish.summarize(matrix);
        for (int r=0;r<nr;r++) if (rr[r]>=0) {
            var run=data.runs.get(r);
            double fraction=1-measured[r]/(double)nf;
            if (fraction>=.5) highMissing++;
            double estimate=estimates[rr[r]];
            if (!Double.isFinite(estimate)) throw new IOException("Nonfinite protein summary");
            runs.printRecord(r+1,protein,estimate,run.id(),run.group(),run.subject(),
                    (long)data.groupSize.get(run.group())*nf,measured[r],fraction,
                    fraction>=.5 ? "TRUE" : "FALSE",cols-measured[r]);
            reported++;
        }
    }
}
