/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigInteger;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.*;
import java.util.regex.Pattern;

import static java.math.BigInteger.*;

/**
 * Experimental reconstruction of BD's published Sample Tag Analysis, starting
 * at the per-cell tag reads. Reference calls never enter the fit or predictions.
 * https://bd-rhapsody-bioinfo-docs.genomics.bd.com/steps/steps_sample_tag.html
 */
final class BdTagCalls {
    private BdTagCalls() {}

    private static final Pattern COLUMN=Pattern.compile("(SampleTag(?:0[1-9]|1[0-9]|2[0-4])(?:_[A-Za-z0-9]+)?)_Read_Count");
    private static final Pattern CELL=Pattern.compile("[A-Za-z0-9][A-Za-z0-9_.-]*");
    private static final Pattern COUNT=Pattern.compile("[0-9]+");

    private record Row(String cell,long[] reads,long total,int top) {
        long peak() { return reads[top]; }
        long offTop() { return total-peak(); }

        // Strictly more than 75%, without multiplying potentially large counts.
        boolean highQuality() { return peak()>0 && offTop()<=(peak()-1)/3; }
    }

    private record Table(List<String> tags,List<Row> rows) {}

    private static Table read(Path path) throws IOException {
        var tags=new ArrayList<String>();
        var seen=new HashSet<String>();
        var rows=new ArrayList<Row>();
        try (var reader=FollowupSupport.textReader(path)) {
            int n=0;
            String line;
            while ((line=reader.readLine())!=null) {
                n++;
                if (n==1 && line.startsWith("\ufeff")) line=line.substring(1);
                if (tags.isEmpty() && line.startsWith("#")) continue;
                String[] f=line.split(",",-1);
                // Cell IDs, tag headers and integer counts cannot contain commas or quotes.
                for (int i=0;i<f.length;i++) {
                    String v=f[i];
                    if (v.length()>=2 && v.startsWith("\"") && v.endsWith("\""))
                        f[i]=v.substring(1,v.length()-1);
                }
                if (tags.isEmpty()) {
                    if (!(f[0].equals("cell") || f[0].equals("Cell_Index")) || f.length<2 || f.length>25)
                        throw new IOException("Supply the Sample_Tag_ReadsPerCell.csv header and up to 24 tags");
                    for (int i=1;i<f.length;i++) {
                        var m=COLUMN.matcher(f[i]);
                        if (!m.matches() || tags.contains(m.group(1)))
                            throw new IOException("Expected distinct SampleTagNN_hs_Read_Count or equivalent columns");
                        tags.add(m.group(1));
                    }
                    continue;
                }
                if (f.length!=tags.size()+1 || !CELL.matcher(f[0]).matches() || !seen.add(f[0]))
                    throw new IOException("Check field count and unique cell index at Sample Tag reads line "+n);
                long[] counts=new long[tags.size()];
                long total=0;
                int top=0;
                for (int i=0;i<counts.length;i++) {
                    String field=f[i+1];
                    if (!COUNT.matcher(field).matches())
                        throw new IOException("Expected a nonnegative integer at Sample Tag reads line "+n);
                    try {
                        counts[i]=Long.parseLong(field);
                        total=Math.addExact(total,counts[i]);
                    } catch (NumberFormatException | ArithmeticException ex) {
                        throw new IOException("Read count or total exceeds integer range at Sample Tag reads line "+n);
                    }
                    if (counts[i]>counts[top]) top=i;
                }
                rows.add(new Row(f[0],counts,total,top));
            }
        }
        if (rows.isEmpty()) throw new IOException("Supply Sample Tag read counts for the putative cells");
        return new Table(tags,rows);
    }

    // Keep a shared denominator for the slope and intercept. This permits exact
    // comparisons with a strict integer threshold even when the fit is fractional.
    private record Trend(BigInteger slope,BigInteger intercept,BigInteger divisor,String mode) {}
    private record Model(int[] singlets,long[] minimum,BigInteger[] noise,BigInteger totalNoise,
                         int fitted,Trend trend) {}

    private static Model calibrate(Table table,List<String> warnings) {
        int k=table.tags.size();
        int[] singlets=new int[k];
        long[] minimum=new long[k];
        BigInteger[] noise=new BigInteger[k];
        Arrays.fill(noise,ZERO);
        BigInteger sx=ZERO,sy=ZERO,sxx=ZERO,sxy=ZERO;
        int fitted=0;
        for (var row:table.rows) {
            if (!row.highQuality()) continue;
            fitted++;
            int t=row.top;
            if (singlets[t]++==0 || row.peak()<minimum[t]) minimum[t]=row.peak();
            for (int j=0;j<k;j++)
                if (j!=t) noise[j]=noise[j].add(valueOf(row.reads[j]));
            BigInteger x=valueOf(row.total),y=valueOf(row.offTop());
            sx=sx.add(x);
            sy=sy.add(y);
            sxx=sxx.add(x.multiply(x));
            sxy=sxy.add(x.multiply(y));
        }
        var missing=new StringJoiner(", ");
        for (int i=0;i<k;i++) if (singlets[i]==0) missing.add(table.tags.get(i));
        if (missing.length()>0)
            warnings.add("WARNING. No singlet above 75% for "+missing+". These tags cannot pass a threshold. "
                    +"Check the tag panel and coverage.");
        BigInteger n=valueOf(fitted);
        BigInteger d=n.multiply(sxx).subtract(sx.multiply(sx));
        Trend trend;
        if (fitted==0) {
            trend=new Trend(ZERO,ZERO,ONE,"unavailable");
            warnings.add("WARNING. No calibration cells. All predictions are Undetermined.");
        } else if (d.signum()==0) {
            trend=new Trend(ZERO,sy,n,"constant_depth");
            warnings.add("WARNING. All calibration cells have identical depth. Using mean off-tag noise.");
        } else {
            trend=new Trend(n.multiply(sxy).subtract(sx.multiply(sy)),
                    sxx.multiply(sy).subtract(sx.multiply(sxy)),d,"ols");
        }
        if (fitted>0 && sy.signum()==0)
            warnings.add("WARNING. No off-tag reads in calibration cells. Applying no noise subtraction.");
        return new Model(singlets,minimum,noise,sy,fitted,trend);
    }

    private static double ratio(BigInteger a,BigInteger b) {
        return a.doubleValue()/b.doubleValue();
    }

    private static void writeModel(Path out,List<String> tags,Model model) throws IOException {
        Trend fit=model.trend;
        try (var writer=Files.newBufferedWriter(out.resolve("tag-model.tsv"),StandardOpenOption.CREATE_NEW)) {
            writer.write("tag\thigh_quality_singlets\tminimum_reads\tnoise_reads\tnoise_fraction\ttotal_noise"
                    +"\tfit_singlets\tnoise_slope\tnoise_intercept\tfit_mode\n");
            for (int i=0;i<tags.size();i++) {
                String minimum=model.singlets[i]==0?"":Long.toString(model.minimum[i]);
                writer.write(tags.get(i)+"\t"+model.singlets[i]+"\t"+minimum+"\t"+model.noise[i]+"\t"
                        +ratio(model.noise[i],model.totalNoise.max(ONE))+"\t"+model.totalNoise+"\t"
                        +model.fitted+"\t"+ratio(fit.slope,fit.divisor)+"\t"+ratio(fit.intercept,fit.divisor)
                        +"\t"+fit.mode+"\n");
            }
        }
    }

    static Map<String,String> call(Path reads,Path out,List<String> warnings) throws IOException {
        Table table=read(reads);
        warnings.add("WARNING. Experimental tag predictions only. BD describes a trend line without all fit details. "
                +"This calculation fits total off-tag reads against depth by ordinary least squares with an intercept "
                +"on singlets above 75%. After noise correction every cell must strictly exceed each tag's own minimum "
                +"to pass that tag. Check discrepancies against supplied calls before use.");
        Model model=calibrate(table,warnings);
        writeModel(out,table.tags,model);
        Trend fit=model.trend;
        BigInteger denominator=fit.divisor.multiply(model.totalNoise.max(ONE));
        var predictions=new LinkedHashMap<String,String>();
        int bounded=0;
        try (var writer=Files.newBufferedWriter(out.resolve("tag-predictions.tsv"),StandardOpenOption.CREATE_NEW)) {
            writer.write("cell\ttotal_reads\ttop_tags\ttop_reads\thigh_quality\traw_off_top\texpected_noise"
                    +"\toff_top_residual\tpassing_tags\tprediction");
            for (String tag:table.tags) writer.write("\t"+tag+"_residual");
            writer.write("\n");
            for (var row:table.rows) {
                BigInteger depth=valueOf(row.total);
                BigInteger raw=fit.slope.multiply(depth).add(fit.intercept);
                BigInteger estimate=raw.max(ZERO).min(depth.multiply(fit.divisor));
                if (!estimate.equals(raw)) bounded++;
                var top=new StringJoiner(",");
                var passing=new ArrayList<String>();
                var adjusted=new StringBuilder();
                for (int i=0;i<table.tags.size();i++) {
                    String tag=table.tags.get(i);
                    if (row.total!=0 && row.reads[i]==row.peak()) top.add(tag);
                    // Signed corrections are retained for inspection, even when negative.
                    BigInteger corrected=valueOf(row.reads[i]).multiply(denominator)
                            .subtract(estimate.multiply(model.noise[i]));
                    adjusted.append('\t').append(ratio(corrected,denominator));
                    if (model.singlets[i]>0 && corrected.compareTo(valueOf(model.minimum[i]).multiply(denominator))>0)
                        passing.add(tag);
                }
                String result=switch (passing.size()) {
                    case 0 -> "Undetermined";
                    case 1 -> passing.get(0);
                    default -> "Multiplet";
                };
                predictions.put(row.cell,result);
                BigInteger residual=valueOf(row.offTop()).multiply(fit.divisor).subtract(estimate);
                writer.write(row.cell+"\t"+row.total+"\t"+top+"\t"+row.peak()+"\t"+row.highQuality()+"\t"
                        +row.offTop()+"\t"+ratio(estimate,fit.divisor)+"\t"+ratio(residual,fit.divisor)+"\t"
                        +String.join(",",passing)+"\t"+result+adjusted+"\n");
            }
        }
        if (bounded>0) warnings.add("WARNING. Expected noise was restricted to zero through total reads for "
                +bounded+" cells. Review low-depth cells and tag-predictions.tsv.");
        return predictions;
    }
}
