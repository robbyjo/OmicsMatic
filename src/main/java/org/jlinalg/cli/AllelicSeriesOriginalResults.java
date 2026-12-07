/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;

final class AllelicSeriesOriginalResults {
    private AllelicSeriesOriginalResults() {}

    static void check(String op,Map<String,String> opts,Path dir,Map<String,Object> details,List<String> warnings) throws IOException {
        Path versionFile = artifact(dir,"runtime-versions.txt");
        String version;
        try (var reader = Files.newBufferedReader(versionFile)) { version=reader.readLine(); }
        if (version == null || !version.startsWith("AllelicSeries ") || !AllelicSeriesOriginal.RELEASES.contains(version.substring("AllelicSeries ".length())))
            throw new IOException("Missing supported AllelicSeries release evidence");
        details.put("original_release",version.substring("AllelicSeries ".length()));
        if (op.equals("original-sumstats")) {
            artifact(dir,"original/sumstats.rds");
            validateSummary(dir,details);
            return;
        }
        artifact(dir,"original/fit.rds");
        var seen = new ArrayList<String>();
        var absent = new ArrayList<String>();
        boolean only = op.equals("original-genotype") && "true".equals(opts.get("omni-only"));
        try (var reader = Files.newBufferedReader(artifact(dir,"pvalues.tsv"))) {
            var head = AshrOriginalResults.header(reader,"test","type","pval");
            for (String line; (line=reader.readLine())!=null;) {
                var row = AshrOriginalResults.row(line,head.size());
                String test = row[head.get("test")], type = row[head.get("type")];
                if (test.isBlank() || seen.contains(test) || !List.of("omni","burden","skat").contains(type))
                    throw new IOException("Duplicate or unrecognized original test row: "+test);
                double p=AshrOriginalResults.numeric(row[head.get("pval")]);
                if (p<0 || p>1) throw new IOException("Invalid AllelicSeries p-value for "+test);
                if (Double.isNaN(p)) absent.add(test);
                seen.add(test);
            }
        }
        if (!seen.contains("omni") || absent.contains("omni")) throw new IOException("No finite omnibus test was returned");
        if (op.equals("original-summary") && !seen.equals(List.of("baseline","sum_count","allelic_skat","omni")))
            throw new IOException("COASTSS returned incomplete or reordered component tests");
        if (op.equals("original-genotype") && (only ? seen.size()!=1 : seen.size()<2))
            throw new IOException("Unexpected number of original genotype component tests");
        if (!absent.isEmpty()) warnings.add("Original component p-value(s) were unavailable: "+String.join(", ",absent)+". Inspect allele counts, LD and the components contributing to the omnibus test.");
        details.put("original_tests",seen);
        if (only) return;
        int effectRows=0, incomplete=0;
        try (var reader = Files.newBufferedReader(artifact(dir,"betas.tsv"))) {
            var head=AshrOriginalResults.header(reader,"test","beta","se");
            for (String line; (line=reader.readLine())!=null;) {
                var row=AshrOriginalResults.row(line,head.size());
                if (row[head.get("test")].isBlank()) throw new IOException("Missing original effect test name");
                double beta=AshrOriginalResults.numeric(row[head.get("beta")]);
                double se=AshrOriginalResults.numeric(row[head.get("se")]);
                if (se<0) throw new IOException("Negative reported standard error");
                if (!Double.isFinite(beta) || !Double.isFinite(se)) incomplete++;
                effectRows++;
            }
        }
        if (effectRows==0) throw new IOException("No original effect-size rows");
        if (incomplete>0) warnings.add(incomplete+" original effect-size row(s) have missing or nonfinite beta/SE. Review the per-category counts and the fitted model before interpretation.");
        details.put("effect_rows",effectRows);
        if (op.equals("original-genotype")) {
            try (var reader = Files.newBufferedReader(artifact(dir,"counts.tsv"))) {
                var head=AshrOriginalResults.header(reader,"anno","alleles","variants","carriers");
                int n=0;
                for (String line; (line=reader.readLine())!=null;) {
                    var row=AshrOriginalResults.row(line,head.size());
                    for (String key : List.of("anno","alleles","variants","carriers")) {
                        double count = AshrOriginalResults.numeric(row[head.get(key)]);
                        if (!Double.isFinite(count) || count < 0) throw new IOException("Invalid original genotype count "+key);
                    }
                    n++;
                }
                if (n==0) throw new IOException("No original genotype count rows");
                details.put("count_rows",n);
            }
        }
    }
    private static Path artifact(Path dir,String name) throws IOException {
        Path p=dir.resolve(name);
        if (!Files.isRegularFile(p) || Files.size(p)==0) throw new IOException("Missing or empty scientific product "+name);
        return p;
    }
    private static void validateSummary(Path dir,Map<String,Object> detail) throws IOException {
        var variants=new ArrayList<String>();
        var ids=new HashSet<String>();
        try(var reader=Files.newBufferedReader(artifact(dir,"sumstats.tsv"))) {
            var head=AshrOriginalResults.header(reader,"id","anno","beta","se","maf","p");
            for (String line; (line=reader.readLine())!=null;) {
                var row=AshrOriginalResults.row(line,head.size());
                String id=row[head.get("id")];
                if (id.isEmpty() || !ids.add(id)) throw new IOException("Duplicate or empty summary SNP ID "+id);
                for (String name:List.of("anno","beta","se","maf","p")) {
                    double v=AshrOriginalResults.numeric(row[head.get(name)]);
                    if (!Double.isFinite(v) || (name.equals("se") && v<=0) || (List.of("maf","p").contains(name) && (v<0 || v>1)))
                        throw new IOException("Invalid "+name+" for SNP "+id);
                }
                variants.add(id);
            }
        }
        if (variants.isEmpty()) throw new IOException("No original per-variant summary statistics");
        try (var reader=Files.newBufferedReader(artifact(dir,"ld.tsv"))) {
            var names=AshrOriginalResults.header(reader,"id");
            var expected=new ArrayList<>(List.of("id"));
            expected.addAll(variants);
            if (!expected.equals(new ArrayList<>(names.keySet()))) throw new IOException("LD correlation headers differ from summary variant IDs");
            for (int i=0; i<variants.size(); i++) {
                String line=reader.readLine();
                if (line==null) throw new IOException("Incomplete LD matrix");
                var row=AshrOriginalResults.row(line,names.size());
                if (!row[0].equals(variants.get(i))) throw new IOException("Original LD axis differs");
                for (int j=1; j<row.length; j++) {
                    double value=AshrOriginalResults.numeric(row[j]);
                    if (!Double.isFinite(value) || Math.abs(value)>1+1e-8 || (j==i+1 && Math.abs(value-1)>1e-8))
                        throw new IOException("Invalid LD correlation for "+row[0]);
                }
            }
            if (reader.readLine()!=null) throw new IOException("Too many LD rows");
        }
        detail.put("summary_variants",variants.size());
    }
}
