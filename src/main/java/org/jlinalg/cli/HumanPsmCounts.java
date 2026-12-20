/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Human interact pepXML spectral counts under three explicit protein assignment rules. */
final class HumanPsmCounts {
    private HumanPsmCounts() {}
    private static final Pattern ID=Pattern.compile("(rev_)?(contam_)?sp\\|([A-Z0-9]+(?:-[0-9]+)?)\\|([A-Z0-9_]+)");
    private static final List<String> COUNTERS=List.of("spectra","kept","rejected","decoy","mixed",
            "contaminant","below_probability","shared","residual_over_0_001");
    record Decision(String name,List<String> targets) {}

    static Decision classify(HumanPsmXml.Psm p,double cutoff,boolean estimate) {
        var targets=new ArrayList<String>();
        int decoys=0;
        boolean contaminant=false;
        var assigned=new HashSet<String>();
        for (String id:p.proteins()) {
            var match=ID.matcher(id);
            if (!match.matches())
                throw new IllegalArgumentException("Unexpected protein ID at spectrum index "+p.index());
            boolean reverse=match.group(1)!=null;
            boolean foreign=match.group(2)!=null;
            if (reverse) decoys++;
            if (foreign) contaminant=true;
            if (reverse || foreign) continue;
            if (!match.group(4).endsWith("_HUMAN"))
                throw new IllegalArgumentException("Check human target database at spectrum index "+p.index());
            if (!assigned.add(match.group(3)))
                throw new IllegalArgumentException("Repeated accession at spectrum index "+p.index());
            targets.add(match.group(3));
        }
        String status=p.rejected()?"rejected"
                :decoys>0 && decoys<p.proteins().size()?"mixed"
                :decoys>0 && !(estimate && contaminant)?"decoy"
                :contaminant?"contaminant"
                :p.probability()<cutoff?"below_probability":"kept";
        return new Decision(status,targets);
    }

    private static Map<String,Long> empty(List<String> counters) {
        Map<String,Long> counts=new TreeMap<>();
        for (String key:counters) counts.put(key,0L);
        return counts;
    }

    private static void record(HumanPsmXml.Psm p,String name,double cutoff,Map<String,long[]> byProtein,
                               Map<String,Long> counts,Writer log,HumanPsmQvalue profile) {
        var decision=classify(p,profile==null?cutoff:0,profile!=null);
        var match=profile==null?null:profile.decide(name,p,decision.name);
        String label=match==null?decision.name:match.decision();
        counts.merge("spectra",1L,Long::sum);
        counts.merge(label,1L,Long::sum);
        if (Math.abs(p.residual())>0.001) counts.merge("residual_over_0_001",1L,Long::sum);
        if (label.equals("kept")) {
            List<String> accessions=decision.targets;
            if (accessions.isEmpty()) throw new IllegalArgumentException("Missing target assignment");
            if (accessions.size()>1) counts.merge("shared",1L,Long::sum);
            for (int i=0;i<accessions.size();i++) {
                long[] c=byProtein.computeIfAbsent(accessions.get(i),k->new long[3]);
                if (i==0) c[0]++;
                if (accessions.size()==1) c[1]++;
                c[2]++;
            }
        }
        try {
            log.write(name+"\t"+p.index()+"\t"+p.spectrum()+"\t"+p.scan()+"\t"+p.charge()+"\t"
                    +p.peptide()+"\t"+String.join(",",p.proteins())+"\t"+p.probability()+"\t"
                    +p.hyperscore()+"\t"+p.expect()+"\t"+p.residual()+"\t"+label+(match==null?"":match.suffix())+"\n");
        } catch (IOException ex) {
            throw new UncheckedIOException(ex);
        }
    }

    static Map<String,Long> run(Map<String,Path> files,Map<String,List<String>> layout,Path folder,
                                double cutoff,HumanPsmQvalue profile,List<String> warnings) throws IOException {
        var counters=new ArrayList<>(COUNTERS);
        if (profile!=null) {
            counters.set(counters.indexOf("below_probability"),"above_q");
            counters.add("unestimable");
            profile.fit(files,layout,folder,warnings);
        }
        var totals=empty(counters);
        Map<String,Map<String,long[]>> proteins=new TreeMap<>();
        try (var runs=Files.newBufferedWriter(folder.resolve("runs.tsv"));
             var assignments=Files.newBufferedWriter(folder.resolve("proteins.tsv"));
             var matches=Files.newBufferedWriter(folder.resolve("spectra.tsv"));
             var source=Files.newBufferedWriter(folder.resolve("provenance.tsv"))) {
            runs.write("run\tstate\tassay\treplicate\t"+String.join("\t",counters)+"\n");
            assignments.write("run\taccession\tprimary\tunique\tinclusive\n");
            matches.write("run\tindex\tspectrum\tscan\tcharge\tpeptide\tproteins\tprobability\thyperscore\texpect\tmass_residual_da\tdecision"
                    +(profile==null?"":"\tpool\tscore\tq")+"\n");
            source.write("run\tsearch_engine\tsearch_engine_version\tanalysis_summaries\tprobability_element\n");
            for (var group:layout.entrySet()) {
                String[] labels=group.getKey().split("/");
                int replicate=0;
                for (String run:group.getValue()) {
                    var byProtein=new TreeMap<String,long[]>();
                    var counts=empty(counters);
                    var analyses=HumanPsmXml.read(files.get(run),run,
                            p->record(p,run,cutoff,byProtein,counts,matches,profile));
                    if (counts.get("spectra")==0)
                        throw new IOException("No spectra in "+run+". Restore the complete report. "
                                +"An empty replicate cannot be scored as zero");
                    proteins.put(run,byProtein);
                    source.write(run+"\tX! Tandem\t"+HumanPsmXml.VERSION+"\t"+String.join(",",analyses)
                            +"\tpeptideprophet_result\n");
                    runs.write(run+"\t"+labels[0]+"\t"+labels[1]+"\t"+(++replicate));
                    for (String key:counters) {
                        runs.write("\t"+counts.get(key));
                        totals.merge(key,counts.get(key),Long::sum);
                    }
                    runs.write("\n");
                    if (counts.get("kept")==0) warnings.add("WARNING. No retained spectra for "+run
                            +". Check the report and selected cutoff before interpreting zeros.");
                    for (var row:byProtein.entrySet()) {
                        long[] v=row.getValue();
                        assignments.write(run+"\t"+row.getKey()+"\t"+v[0]+"\t"+v[1]+"\t"+v[2]+"\n");
                    }
                }
            }
        } catch (UncheckedIOException ex) {
            throw ex.getCause();
        }
        totals.put("runs",(long)proteins.size());
        totals.put("protein_rows",proteins.values().stream().mapToLong(Map::size).sum());
        totals.put("output_rows",totals.get("kept"));
        if (totals.get("shared")>0) warnings.add("WARNING. "+totals.get("shared")
                +" retained spectra have multiple proteins. Inspect all three assignment rules.");
        if (totals.get("residual_over_0_001")>0) warnings.add("WARNING. "+totals.get("residual_over_0_001")
                +" spectra exceed 0.001 Da absolute residual. Inspect spectra.tsv. Masses were left unchanged.");
        if (profile!=null) totals.put("unestimable_pools",(long)profile.unavailable());
        if (files.containsKey("published") && profile!=null && profile.unavailable()>0)
            warnings.add("UNESTIMABLE. Published comparisons skipped because an unavailable pool cannot represent zero counts.");
        else if (files.containsKey("published") && totals.get("kept")>0)
            totals.putAll(HumanPsmComparison.compare(files.get("published"),folder,proteins,layout,warnings));
        return totals;
    }
}
