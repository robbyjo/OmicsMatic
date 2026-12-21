/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Cross-study nomination for the GLEANR Pan-UKBB PLINK 1.9 workflow (P244). */
final class GleanrPriority {
    private GleanrPriority() {}

    static final String HELP = """
            plink-clump --gleanr-studies ROSTER --variant-qc TABLE --hapmap3 TABLE
              --reference-ids IDS --bfile PANEL --out NEW [--keep FID_IID]
              [--compare-plink GENETICS_PLINK19] [--timeout-seconds 3600]
              Roster columns: trait, file. Supply one tab-separated SNP, P report per study
              with optional FRQ. Use raw Pan-UKBB QC fields, HapMap3 ID and matching GRCh37
              chromosome:position:allele:allele reference IDs. BIM IDs use chromosome:position.
              P in priority.tsv and clump reports is a ranking score, not a significance test.
              See docs/literature/plink-gleanr.md for filters, mapping and tie behavior.
            """;

    static final class Hit {
        int studies;
        int lastStudy;
        double minP=1;
        double score(int total) { return 1.0-studies/(total+1.0); }
    }

    private static long scan(Pin file, int study, Map<String,Hit> hits, List<String> warnings,
                             VariantScoreAnalysis.TableWriter audit, String trait) throws IOException {
        long rows=0, passed=0, low=0;
        boolean frequency;
        try (var table=PhmTables.open(file.path(),"P")) {
            var header=table.getHeaderNames();
            if (header.contains("SNP")==header.contains("variant"))
                throw new IOException("Supply exactly one of SNP and variant for "+trait);
            String idColumn=header.contains("SNP") ? "SNP" : "variant";
            frequency=header.contains("FRQ");
            for (var row:table) {
                rows++;
                double p=PhmTables.number(row,"P");
                if (p<0 || p>1) throw new IOException("P outside [0,1] in "+trait+" at row "+rows);
                if (p>=1e-5) continue;
                String id=PhmTables.field(row,idColumn);
                if (id.contains("rs28463616"))
                    warnings.add("The published Python script pauses at rs28463616 before FRQ filtering. Review "+id+" in "+trait+".");
                if (frequency) {
                    double f=PhmTables.number(row,"FRQ");
                    if (f<0 || f>1) throw new IOException("FRQ outside [0,1] in "+trait+" at row "+rows);
                    // unionVariants.py uses the reported frequency here, not folded MAF.
                    if (f<.01) { low++; continue; }
                }
                if (!id.equals(id.strip())) throw new IOException("Padded variant ID in "+trait);
                Hit hit=hits.computeIfAbsent(id,k->new Hit());
                if (hit.lastStudy==study)
                    throw new IOException("Repeated qualifying variant "+id+" in "+trait+". Resolve duplicate tests within the study");
                hit.lastStudy=study;
                hit.studies++;
                hit.minP=Math.min(hit.minP,p);
                passed++;
            }
        }
        if (rows==0) throw new IOException("No association rows in "+trait);
        if (!frequency) warnings.add("No FRQ in "+trait+". Confirm upstream allele frequency QC.");
        audit.printRecord(trait,rows,passed,low,frequency,file.sha256());
        return passed;
    }

    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        for (String key:opts.keySet()) if (!Set.of("gleanr-studies","variant-qc","hapmap3","reference-ids",
                "bfile","keep","compare-plink","timeout-seconds","out").contains(key))
            throw new IOException("--"+key+" conflicts with the GLEANR clumping profile");
        FollowupSupport.required(opts,"bfile");
        if (opts.containsKey("timeout-seconds") && !opts.containsKey("compare-plink"))
            throw new IOException("--timeout-seconds requires --compare-plink");
        Pin roster=AnalysisFileSupport.input(opts,"gleanr-studies");
        Pin qc=AnalysisFileSupport.input(opts,"variant-qc");
        Pin hm=AnalysisFileSupport.input(opts,"hapmap3");
        Pin ref=AnalysisFileSupport.input(opts,"reference-ids");
        var hits=new HashMap<String,Hit>();
        var files=new LinkedHashMap<Path,Pin>();
        var traits=new HashSet<String>();
        long total=0;
        try (var table=PhmTables.open(roster.path(),"trait","file");
             var audit=output(dir,"studies.tsv","trait","rows","hits","low_frq","frq_supplied","sha256")) {
            for (var row:table) {
                String trait=PhmTables.field(row,"trait");
                Path path=roster.path().getParent().resolve(PhmTables.field(row,"file")).normalize().toRealPath();
                if (!trait.equals(trait.strip()) || !traits.add(trait) || files.containsKey(path))
                    throw new IOException("Use unique trait identifiers and study files and remove padded IDs");
                Pin file=Pin.read(path);
                files.put(path,file);
                total+=scan(file,traits.size(),hits,warnings,audit,trait);
            }
        }
        int n=traits.size();
        if (n<2) throw new IOException("Provide at least two studies in the complete roster");
        // All reports contribute to the denominator, even those without hits.
        manifest.put("study_count",n);
        manifest.put("qualifying_study_rows",total);
        manifest.put("nominated_rsids",hits.size());
        manifest.put("gleanr_input_sha256",Map.of("roster",roster.sha256(),"variant_qc",qc.sha256(),
                "hapmap3",hm.sha256(),"reference_ids",ref.sha256()));
        manifest.put("priority","1 - hit studies / (all studies + 1)");
        warnings.add("RANKING SCORE. P in priority.tsv, clumped.tsv, members.tsv and missing-index.tsv is a cross-study "
                +"score. Do not interpret it or the clump bins as association significance. Review study counts and ties.");
        var selected=GleanrVariants.prepare(dir,qc.path(),hm.path(),ref.path(),hits,n,manifest,warnings);
        if (selected.isEmpty()) {
            manifest.put("clumps",0);
            manifest.put("report_state","NO_ELIGIBLE_INDEX");
            warnings.add("NO RESULT. No candidate survived. Check P and FRQ, HapMap3 membership, QC and GRCh37 mappings. No clump comparison ran.");
        } else {
            Pin bim=Pin.read(Path.of(opts.get("bfile")+".bim"));
            GleanrVariants.validatePanel(bim.path(),selected);
            var profile=new LinkedHashMap<>(opts);
            profile.put("p1","1");
            profile.put("p2","1");
            profile.put("r2","0.2");
            profile.put("kb","250");
            PlinkClumpCli.execute(profile,dir,manifest,warnings,dir.resolve("priority.tsv"));
            bim.check();
            GleanrVariants.exportLeads(dir,selected,hits,qc.path(),warnings,manifest);
        }
        for (var file:files.values()) file.check();
        for (var file:List.of(roster,qc,hm,ref)) file.check();
    }
}
