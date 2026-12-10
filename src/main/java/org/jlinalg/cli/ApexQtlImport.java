/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Converts original APEX cohort stores to native, ALT-oriented sufficient statistics. */
final class ApexQtlImport {
    static final String HELP="""
            apex-qtl import-original --studies FILE --genes FILE --build NAME --source-dir DIR
              [--rscript PATH] [--timeout-seconds N] --out NEW
            The study/prefix TSV names original APEX cis and store prefixes. The one-column gene TSV
            has the header gene. The pinned original Apex2R reader exports scores.tsv, covariance.tsv
            and import-summary.tsv in the expression units of the input cohort store.
            """;
    private ApexQtlImport() {}
    static int run(String[] args,PrintStream output,PrintStream error) {
        if (args.length==0 || (args.length==1 && Set.of("help","-h","--help").contains(args[0]))) {
            output.print(HELP);return 0;
        }
        try {
            var opts=FollowupSupport.options(args,Set.of("studies","genes","build","source-dir","rscript","timeout-seconds","out"));
            return VariantScoreAnalysis.execute("apex-qtl","import-original",opts,output,error,
                    (dir,meta,warnings)->execute(opts,dir,meta,warnings));
        } catch (IllegalArgumentException e) {error.println("FAIL2. "+e.getMessage()+". See apex-qtl import-original --help.");return 2;}
    }

    static Set<String> genes(Path file,Path staged) throws IOException {
        var ids=new TreeSet<String>();
        try (var r=FollowupSupport.textReader(file)) {
            if (!"gene".equals(r.readLine())) throw new IOException("Expected one TSV column headed gene.");
            for (String id;(id=r.readLine())!=null;) {
                if (id.isBlank() || !id.equals(id.strip()) || id.indexOf('\t')>=0 || !ids.add(id))
                    throw new IOException("Use one distinct nonempty gene ID per row.");
            }
        }
        if (ids.isEmpty()) throw new IOException("Select at least one gene.");
        try (var writer=Files.newBufferedWriter(staged)) {
            writer.write("gene\n");
            for (String id:ids) {writer.write(id);writer.write('\n');}
        }
        return ids;
    }

    private record Block(String gene,String study) {}
    private record Counts(int variants,long covariances) {}

    private static void execute(Map<String,String> opts,Path dir,Map<String,Object> meta,List<String> warnings) throws Exception {
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",3600,1,604800);
        String build=FollowupSupport.required(opts,"build");
        if (!build.matches("[A-Za-z0-9_.-]+")) throw new IOException("Supply one nonempty genome-build identifier.");
        Path work=Files.createDirectory(dir.resolve("runtime")).toAbsolutePath();
        try {
            Apex2rCli.stageSource(opts,work,meta);
            Path studies=Path.of(FollowupSupport.required(opts,"studies")).toRealPath();
            Path geneFile=Path.of(FollowupSupport.required(opts,"genes")).toRealPath();
            String studyHash=FollowupSupport.hash(studies),geneHash=FollowupSupport.hash(geneFile);
            Path canonical=work.resolve("studies.tsv"),geneList=work.resolve("genes.tsv");
            Apex2rCli.normalizeStudies(studies,canonical,meta);
            Set<String> studiesSet=new HashSet<>();
            for (String[] row:Apex2rCli.table(canonical,"study\tprefix")) studiesSet.add(row[0]);
            var requested=genes(geneFile,geneList);
            var engine=Apex2rCli.prepareR(opts,work,meta,"apex2r-import.R",timeout);
            Apex2rCli.invoke(List.of(engine.executable(),"--vanilla",engine.driver().toString(),canonical.toString(),
                    geneList.toString(),dir.toAbsolutePath().toString(),build),work,timeout,false);
            var counts=verify(dir,requested,studiesSet,build);
            var verified=new HashMap<String,Object>();
            Apex2rCli.normalizeStudies(studies,work.resolve("verified-studies.tsv"),verified);
            if (!meta.get("cohort_files_sha256").equals(verified.get("cohort_files_sha256")) ||
                    !FollowupSupport.hash(studies).equals(studyHash) || !FollowupSupport.hash(geneFile).equals(geneHash))
                throw new IOException("A cohort input or manifest changed during conversion. Restore and retry.");
            meta.put("studies_sha256",studyHash);meta.put("genes_sha256",geneHash);meta.put("build",build);
            meta.put("requested_genes",requested.size());meta.put("available_gene_study_blocks",counts.size());
            meta.put("score_rows",counts.values().stream().mapToLong(Counts::variants).sum());
            meta.put("covariance_rows",counts.values().stream().mapToLong(Counts::covariances).sum());
            meta.put("scores_sha256",FollowupSupport.hash(dir.resolve("scores.tsv")));
            meta.put("covariance_sha256",FollowupSupport.hash(dir.resolve("covariance.tsv")));
            ApexStorePrecision.write(dir,meta);
            if ((long)requested.size()*studiesSet.size()!=counts.size())
                warnings.add("Some requested gene/study blocks were unavailable. Compare import-summary.tsv with your manifests before meta-analysis.");
        } finally {FollowupSupport.removeTree(work);}
    }

    static Map<Block,Counts> verify(Path dir,Set<String> requested,Set<String> studies,String build) throws IOException {
        var actual=new HashMap<Block,Counts>();
        try (var score=new ApexQtlData.Rows(dir.resolve("scores.tsv"));var cov=new ApexQtlData.Rows(dir.resolve("covariance.tsv"))) {
            for (String col:List.of("study","variant1","variant2","covariance")) cov.table.column(col);
            while (score.gene()!=null) {
                var g=ApexQtlData.gene(score);
                if (!requested.contains(g.name()) || !build.equals(g.build())) throw new IOException("Unexpected imported gene or build: "+g.name());
                var members=new HashMap<String,Map<String,Integer>>();
                var seen=new HashMap<String,BitSet>();
                for (var st:g.cohorts()) {
                    if (!studies.contains(st.name())) throw new IOException("Unexpected imported study "+st.name());
                    var ids=new HashMap<String,Integer>();
                    for (var variant:st.variants().values()) ids.put(variant.key().toString(),ids.size());
                    if ((long)ids.size()*(ids.size()-1)/2>Integer.MAX_VALUE) throw new IOException("Imported gene exceeds covariance index size");
                    members.put(st.name(),ids);seen.put(st.name(),new BitSet());
                }
                while (g.name().equals(cov.gene())) {
                    String st=cov.get("study");var ids=members.get(st);
                    if (ids==null) throw new IOException("Unexpected covariance study: "+st);
                    Integer a=ids.get(cov.get("variant1")),b=ids.get(cov.get("variant2"));
                    if (a==null || b==null || a.equals(b)) throw new IOException("Imported covariance keys differ from local score keys");
                    int hi=Math.max(a,b),lo=Math.min(a,b),k=(int)((long)hi*(hi-1)/2+lo);
                    if (seen.get(st).get(k)) throw new IOException("Duplicate imported covariance pair");
                    seen.get(st).set(k);
                    ApexQtlData.finite(cov.get("covariance"),"covariance");
                    cov.advance();
                }
                for (var st:g.cohorts()) {
                    int n=st.variants().size();long total=(long)n*(n-1)/2;
                    if (seen.get(st.name()).cardinality()!=total) throw new IOException("Missing original covariance values for "+g.name()+"/"+st.name());
                    actual.put(new Block(g.name(),st.name()),new Counts(n,total));
                }
            }
            if (cov.gene()!=null) throw new IOException("Unexpected covariance gene: "+cov.gene());
        }
        var reported=new HashMap<Block,Counts>();
        try (var table=new OmniPathTable(dir.resolve("import-summary.tsv"))) {
            int g=table.column("gene"),s=table.column("study"),v=table.column("variants"),c=table.column("covariances");
            for (String[] row;(row=table.next())!=null;) {
                if (reported.put(new Block(row[g],row[s]),new Counts(Integer.parseInt(row[v]),Long.parseLong(row[c])))!=null)
                    throw new IOException("Duplicate import-summary entry");
            }
        }
        if (!actual.equals(reported) || actual.isEmpty()) throw new IOException("No verified gene blocks or the import row counts disagree. Check gene names and input stores.");
        return actual;
    }
}
