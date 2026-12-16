/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

final class CbioportalExpressionInput {
    private CbioportalExpressionInput() {}
    record Assay(String name,String profile,Map<String,Double> values) {}
    record Outcome(double time,boolean event) {}

    static List<Assay> assays(Path study,Path list,String gene,String entrez,Set<String> sampleIds,
                              Map<String,Object> manifest) throws IOException {
        var assays=new ArrayList<Assay>();
        var names=new HashSet<String>();
        var profiles=new HashSet<String>();
        var hashes=new LinkedHashMap<String,String>();
        try (var rows=IntogenTables.open(list,List.of("assay","profile"))) {
            for (var row:rows) {
                String name=CbioportalStudyInput.id(row,"assay"), id=CbioportalStudyInput.id(row,"profile");
                if (!id.matches("[A-Za-z0-9][A-Za-z0-9_.-]*") || !names.add(name) || !profiles.add(id))
                    throw new IOException("Use distinct assay names and valid, distinct profile IDs: "+id);
                Path path=study.resolve("profiles").resolve(id+".tsv");
                assays.add(new Assay(name,id,measurements(path,gene,entrez,sampleIds)));
                hashes.put(id,FollowupSupport.hash(path));
            }
        }
        if (assays.isEmpty()) throw new IOException("Supply at least one expression profile in the assay table");
        manifest.put("assay_order_sha256",FollowupSupport.hash(list));
        manifest.put("expression_profile_sha256",hashes);
        return assays;
    }
    private static Map<String,Double> measurements(Path file,String gene,String entrez,Set<String> sampleIds) throws IOException {
        var result=new LinkedHashMap<String,Double>();
        try (var rows=IntogenTables.open(file,List.of())) {
            List<String> header=rows.getHeaderNames();
            String symbol=column(header,"Hugo_Symbol"), geneId=column(header,"Entrez_Gene_Id");
            if (gene!=null && symbol==null || entrez!=null && geneId==null)
                throw new IOException("Missing requested gene identifier column in "+file.getFileName());
            var samples=header.stream().filter(sampleIds::contains).toList();
            if (samples.isEmpty()) throw new IOException("No study sample IDs in expression profile "+file.getFileName());
            boolean found=false;
            for (var row:rows) {
                if ((gene!=null && !row.get(symbol).equals(gene)) || (entrez!=null && !row.get(geneId).equals(entrez))) continue;
                if (!row.isConsistent()) throw new IOException("Invalid expression row for "+file.getFileName());
                if (found) throw new IOException("Ambiguous gene in "+file.getFileName()+". Select a unique row using its Entrez ID.");
                found=true;
                for (String sample:samples) {
                    String token=row.get(sample);
                    if (CbioportalStudyInput.missing(token)) continue;
                    double value=IntogenTables.numeric(token);
                    if (!Double.isFinite(value)) throw new IOException("Nonfinite expression in "+file.getFileName()+" for "+sample);
                    result.put(sample,value);
                }
            }
            if (!found) throw new VariantScoreAnalysis.Unavailable("Gene absent from "+file.getFileName()+". Retrieve the corresponding gene and expression profile");
        }
        return result;
    }
    private static String column(List<String> header,String name) {
        return header.stream().filter(name::equalsIgnoreCase).findFirst().orElse(null);
    }
    static Map<String,Outcome> outcomes(Path path,String key,String time,String event) throws IOException {
        var cases=new HashMap<String,Outcome>();
        var seen=new HashSet<String>();
        try (var rows=IntogenTables.open(path,List.of(key,time,event))) {
            for (var row:rows) {
                String id=CbioportalStudyInput.id(row,key);
                if (!seen.add(id)) throw new IOException("Duplicate outcome ID "+id+". Supply one record per "+key+".");
                String duration=row.get(time), status=row.get(event);
                if (CbioportalStudyInput.missing(duration) || CbioportalStudyInput.missing(status)) continue;
                double t=IntogenTables.numeric(duration);
                if (!Double.isFinite(t) || t<0) throw new IOException("Invalid survival time for "+id);
                String code=status.split(":",2)[0].strip();
                if (!code.equals("0") && !code.equals("1"))
                    throw new IOException("Use event 1 or censored 0 (portal STATUS prefixes are accepted) for "+id);
                cases.put(id,new Outcome(t,code.equals("1")));
            }
        }
        return cases;
    }
}
