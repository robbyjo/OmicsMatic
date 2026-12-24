/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset.Sample;
import org.jlinalg.genetics.PlinkSexCheck;
import static org.jlinalg.cli.PlinkSexCheckInputs.*;

/** R039 SPARK QC4 review. Preserve heterozygosity rows first, then new PROBLEM pairs in FAM order. */
final class PlinkSparkReview {
    private PlinkSparkReview() {}
    private record Id(String fid, String iid) {}

    static void write(Path dir, Path file, List<Sample> samples, PlinkSexCheck scan,
                      Map<String,Object> log, List<String> warnings) throws IOException {
        var pending=new HashMap<Id,Integer>();
        int n=samples.size();
        for (int i=0;i<n;i++) {
            var s=samples.get(i);
            pending.put(new Id(s.familyId(),s.individualId()),i);
        }
        int[] order=new int[n];
        double[] rates=new double[n];
        int empty=0, count=0;
        try (var in=table(file)) {
            String first=line(in);
            String header=first==null ? "" : String.join(" ",SPACE.split(first.strip()));
            String base="FID IID O(HOM) E(HOM) N(NM) F";
            int fields=header.equals(base) ? 6 : header.equals(base+" HET_RATE STATUS") ? 8 : 0;
            if (fields==0) throw new IOException("Supply PLINK 1 .het or native het.tsv for --spark-het");
            for (String row; (row=line(in))!=null;) {
                String[] f=SPACE.split(row.strip());
                if (f.length!=fields) throw new IOException("Malformed SPARK heterozygosity row");
                Integer i=pending.remove(new Id(f[0],f[1]));
                if (i==null) throw new IOException("Unexpected or repeated FID/IID in --spark-het");
                int hom, calls;
                try {
                    hom=Integer.parseInt(f[2]);
                    calls=Integer.parseInt(f[4]);
                } catch (NumberFormatException invalid) {
                    throw new IOException("Expected integer O(HOM) and N(NM) in --spark-het at row "+(count+2));
                }
                if (hom<0 || calls<hom) throw new IOException("Check O(HOM) and N(NM) counts in --spark-het");
                order[count++]=i;
                if (calls==0) empty++;
                // The R script does not remove missing values before computing the mean and SD.
                rates[i]=(calls-hom)/(double)calls;
            }
        }
        if (!pending.isEmpty()) throw new IOException("Match every FAM pair once in --spark-het");
        double mean=Arrays.stream(order).mapToDouble(i -> rates[i]).average().orElseThrow();
        double sum=Arrays.stream(order).mapToDouble(i -> {
            double delta=rates[i]-mean;
            return delta*delta;
        }).sum();
        double sd=Math.sqrt(sum/(n-1));
        boolean usable=sd>0 && Arrays.stream(rates).anyMatch(v -> v!=rates[0]);
        if (!usable) warnings.add("SPARK heterozygosity screen unresolved. "+empty+" zero-call rows. "
                +"Review the full sample set and variance. The source comparison selects no heterozygosity "
                +"outliers when the SD is undefined or zero. Sex-check PROBLEM rows remain visible.");
        var union=new LinkedHashSet<Integer>();
        boolean[] outlier=new boolean[n];
        int near=0;
        try (var tab=VariantScoreAnalysis.output(dir,"spark-review.tsv","FID","IID","HET_RATE","Z",
                "HET_SCREEN","SEX_STATUS")) {
            for (int i:order) {
                var s=samples.get(i);
                double z=usable ? (rates[i]-mean)/sd : Double.NaN;
                if (Math.abs(Math.abs(z)-3)<1e-12) near++;
                if (Math.abs(z)>3) {
                    outlier[i]=true;
                    union.add(i);
                }
                tab.printRecord(s.familyId(),s.individualId(),Double.isNaN(rates[i]) ? "NA" : rates[i],
                        usable ? z : "NA",!usable ? "UNRESOLVED" : outlier[i] ? "OUTLIER" : "IN_RANGE",
                        scan.result(i).concordant() ? "OK" : "PROBLEM");
            }
        }
        log.put("spark_heterozygosity_outliers",union.size());
        for (int i=0;i<n;i++) if (!scan.result(i).concordant()) union.add(i);
        try (var flagged=VariantScoreAnalysis.output(dir,"spark-flagged.tsv","FID","IID")) {
            for (int i:union) flagged.printRecord(samples.get(i).familyId(),samples.get(i).individualId());
        }
        log.put("spark_standardization",usable ? "sample SD" : "unresolved");
        log.put("spark_union",union.size());
        if (near>0) warnings.add(near+" SPARK Z scores near the strict threshold. Confirm the boundary in the authors' R environment.");
        warnings.add("SPARK review found "+union.size()+" distinct flagged pairs. Verify the QC4 roster, original "
                +"ID formatting and both screens before using any flag. spark-flagged.tsv includes a header. "
                +"No removal command was run.");
    }
}
