/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

final class NumbatBulk {
    private record Site(String id, String chrom, long pos, double cm, String ref, String alt,
                        String gt, String gene) {}
    private static final class Depth {
        long alt, total;
        boolean missingAlt, missingTotal;
        void add(CSVRecord row) throws IOException {
            boolean noAlt=NumbatTable.missing(row.get("AD")), noDepth=NumbatTable.missing(row.get("DP"));
            long ad=noAlt ? 0 : NumbatTable.count(row,"AD");
            long dp=noDepth ? 0 : NumbatTable.count(row,"DP");
            if (!noAlt && !noDepth && ad>dp) throw new IOException("AD exceeds DP at "+row.get("snp_id"));
            alt=Math.addExact(alt,ad); total=Math.addExact(total,dp);
            missingAlt |= noAlt; missingTotal |= noDepth;
        }
    }

    static void run(Map<String,String> options, Path work, Map<String,Object> manifest, List<String> warnings) throws IOException {
        double nu=NumbatTable.numeric(options.getOrDefault("nu","1"),"nu",false);
        long minDepth=Long.parseLong(options.getOrDefault("min-depth","0"));
        if (nu<0 || minDepth<0) throw new IOException("nu and min-depth must be nonnegative");
        var depths=new HashMap<Site,Depth>();
        long rows=0;
        try (var table=new NumbatTable(ExpansionHunterCli.input(options,"input",manifest),
                "snp_id","CHROM","POS","cM","REF","ALT","GT","gene","AD","DP")) {
            for (CSVRecord row; (row=table.next())!=null;) {
                rows++;
                String gt=row.get("GT");
                if (!(gt.equals("1|0") || gt.equals("0|1")) || NumbatTable.missing(row.get("cM"))) continue;
                var site=new Site(row.get("snp_id"),row.get("CHROM"),NumbatTable.count(row,"POS"),
                        NumbatTable.numeric(row.get("cM"),"cM",false),row.get("REF"),row.get("ALT"),gt,row.get("gene"));
                depths.computeIfAbsent(site,k->new Depth()).add(row);
            }
        }
        var sites=new ArrayList<>(depths.keySet());
        sites.sort(Comparator.comparing(Site::chrom).thenComparingLong(Site::pos).thenComparing(Site::id)
                .thenComparingDouble(Site::cm).thenComparing(Site::ref).thenComparing(Site::alt)
                .thenComparing(Site::gt).thenComparing(Site::gene));
        // R assigns indices before depth filtering and discards singleton chromosomes afterwards.
        var kept=new HashMap<String,Integer>();
        for (Site site:sites) {
            Depth depth=depths.get(site);
            if (!depth.missingTotal && depth.total>=minDepth) kept.merge(site.chrom,1,Integer::sum);
        }
        int emitted=0;
        String chromosome=null;
        double previous=Double.NaN;
        var index=new HashMap<String,Integer>();
        try (var out=VariantScoreAnalysis.output(work,"bulk.tsv","snp_id","CHROM","POS","cM","REF","ALT","GT","gene",
                "AD","DP","AR","snp_index","pBAF","pAD","inter_snp_cm","p_s")) {
            for (Site site:sites) {
                if (!site.chrom.equals(chromosome)) {chromosome=site.chrom; index.clear(); previous=Double.NaN;}
                int snpIndex=index.computeIfAbsent(site.id,k->index.size()+1);
                Depth depth=depths.get(site);
                if (depth.missingTotal || depth.total<minDepth || kept.getOrDefault(chromosome,0)<2) continue;
                boolean paternalAlt=site.gt.equals("1|0");
                double ratio=depth.missingAlt ? Double.NaN : (double)depth.alt/depth.total;
                double distance=site.cm-previous;
                double switchProbability=Double.isNaN(distance) || nu==0 ? 0 : Math.max(-Math.expm1(-2*nu*distance)/2,1e-10);
                out.printRecord(site.id,chromosome,site.pos,site.cm,site.ref,site.alt,site.gt,
                        site.gene.isEmpty()?"NA":site.gene,depth.missingAlt?"NA":depth.alt,depth.total,
                        ratio,snpIndex,paternalAlt?ratio:1-ratio,depth.missingAlt?"NA":(paternalAlt?depth.alt:depth.total-depth.alt),
                        Double.isNaN(distance)?"NA":distance,switchProbability);
                previous=site.cm; emitted++;
            }
        }
        manifest.put("input_rows",rows); manifest.put("pseudobulk_sites",emitted);
        manifest.put("nu",nu); manifest.put("min_depth",minDepth);
        if (emitted==0) warnings.add("No chromosome retained two phased sites. Review GT, cM and min-depth.");
    }
}
