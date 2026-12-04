/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;
import static org.jlinalg.cli.FollowupSupport.*;

final class ProphetCli {
    static final String HELP="""
            prophet --mode peptide|protein --inputs runs.tsv --database targets-and-decoys.fasta
                    --philosopher /path/to/philosopher --pool separate|combined --out NEW_DIR
                    [--decoy rev_] [--psm-fdr 0.01] [--peptide-fdr 0.01] [--ion-fdr 0.01]
                    [--protein-fdr 0.01] [--sequential true|false] [--razor true|false]
                    [--timeout-minutes 120]
            Run PeptideProphet on unvalidated pepXML. Protein mode adds ProteinProphet and protein FDR.
            runs.tsv starts with pepxml and optionally spectra. Paths are relative to the sheet.
            Supply the matching target-decoy search database. See docs/prophet.md.
            """;
    private static final Set<String> OPTIONS=Set.of("mode","inputs","database","philosopher","pool","out","decoy",
            "psm-fdr","peptide-fdr","ion-fdr","protein-fdr","sequential","razor","timeout-minutes");
    static final String REPORT_WARNING="Philosopher can choose different leading proteins for shared peptides, or different modification positions and expectation scores for the same ion across runs. Inspect all mapped proteins and the underlying spectrum matches before interpreting gene assignments or modification sites. Check the achieved FDR in logs/filter.log.";
    private static final String BIN_SHA="8050961b457ea09b2ab0e4145f566a4237ce37bb77d4e2adaa8ffaf15fd31029";
    private static final class Missing extends IOException {
        private static final long serialVersionUID=1L;
        Missing(String message) { super(message); }
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts=options(args,OPTIONS);
            String mode=required(opts,"mode"),pool=required(opts,"pool");
            if (!Set.of("peptide","protein").contains(mode) || !Set.of("separate","combined").contains(pool))
                throw new IOException("Choose peptide or protein mode and separate or combined fitting.");
            boolean protein=mode.equals("protein");
            if (!protein && (opts.containsKey("sequential") || opts.containsKey("razor") || opts.containsKey("protein-fdr")))
                throw new IOException("Protein filters require protein mode.");
            int[] rc={0};
            externalTransaction(opts,"prophet",(dir,manifest)->{
                Path work=Files.createDirectory(dir.resolve("work"));
                Path logs=Files.createDirectory(dir.resolve("logs"));
                Path results=Files.createDirectory(work.resolve("results"));
                var warnings=new ArrayList<String>();
                var hashes=new LinkedHashMap<Path,String>();
                try {
                    Path binary=Path.of(required(opts,"philosopher")).toAbsolutePath();
                    if (!Files.isExecutable(binary) || !Files.isRegularFile(binary))
                        throw new Missing("Supply the executable Linux Philosopher 4.2.2 release with --philosopher.");
                    if (!track(binary,hashes).equals(BIN_SHA))
                        throw new Missing("Install the qualified Linux Philosopher 4.2.2 binary listed in docs/prophet.md.");
                    int timeout=integer(opts,"timeout-minutes",120,1,1440);
                    List<String> filterOptions=new ArrayList<>();
                    for(String key:List.of("psm","peptide","ion","protein")) {
                        if (!protein && key.equals("protein")) continue;
                        double value=number(opts,key+"-fdr",0.01);
                        if (!(value>0 && value<=1)) throw new IOException("FDR must be in (0,1].");
                        filterOptions.add("--"+switch(key) {case "peptide"->"pep";case "protein"->"prot";default->key;});
                        filterOptions.add(Double.toString(value));
                    }
                    if(protein) {
                        if(bool(opts,"sequential",false)) filterOptions.add("--sequential");
                        if(bool(opts,"razor",false)) filterOptions.add("--razor");
                    }
                    Path db=Path.of(required(opts,"database")).toRealPath();
                    track(db,hashes);
                    String decoy=opts.getOrDefault("decoy","rev_");
                    if (!decoy.matches("[A-Za-z0-9_.|:-]+")) throw new IOException("Invalid decoy prefix.");
                    auditDatabase(db,decoy);
                    Path sheet=Path.of(required(opts,"inputs")).toRealPath(); track(sheet,hashes);
                    Path stage=Files.createDirectory(work.resolve("inputs"));
                    List<List<String>> runNames=new ArrayList<>();
                    var files=stageInputs(sheet,stage,results,hashes,warnings,runNames);
                    Path temp=Files.createDirectory(work.resolve("temp"));
                    Runner runner=new Runner(binary,work,logs,timeout);
                    runner.start("workspace","workspace","--init","--nocheck","--analytics=false","--temp",temp.toString());
                    runner.start("database","database","--annotate",db.toString());
                    List<String> pep=new ArrayList<>(List.of("peptideprophet","--database",db.toString(),"--decoy",decoy,
                            "--decoyprobs","--ppm","--accmass","--nonparam","--expectscore"));
                    if (pool.equals("combined")) pep.add("--combine");
                    files.forEach(f->pep.add(f.toString()));
                    runner.start("peptide",pep.toArray(String[]::new));
                    var expected=pool.equals("combined")?List.of("interact.pep.xml"):files.stream()
                            .map(f->"interact-"+f.getFileName().toString().replace(".pepXML","")+".pep.xml").toList();
                    Path validated=Files.createDirectory(results.resolve("peptides"));
                    var pp=new ArrayList<String>();
                    try(var summary=Files.newBufferedWriter(results.resolve("model_counts.tsv"))) {
                        summary.write("file\truns\tspectrum_queries\tsearch_hits\tpeptide_probabilities\tprotein_groups\tproteins\n");
                        int modelIndex=0;
                        for(String name:expected) {
                            Path f=stage.resolve(name);
                            var s=ProphetXml.inspect(f);
                            List<String> declared=pool.equals("combined") ? runNames.stream().flatMap(List::stream).sorted().toList() : runNames.get(modelIndex++);
                            List<String> produced=s.runs().stream().map(ProphetCli::runName).sorted().toList();
                            if (!s.root().equals("msms_pipeline_analysis") || !s.peptideModel() || s.probabilities()!=s.hits() || !declared.equals(produced))
                                throw new IOException("Incomplete PeptideProphet probability output: "+name+". Inspect logs/peptide.log.");
                            if (s.hits()==0) warnings.add("No spectrum matches passed the upstream model threshold in "+name+". Check the search scores and model fit.");
                            summary.write(summaryRow(name,s)); pp.add(Files.move(f,validated.resolve(name)).toString());
                        }
                        if (protein) {
                            List<String> infer=new ArrayList<>(List.of("proteinprophet","--output","proteins","--maxppmdiff","2000000"));
                            infer.addAll(pp);
                            runner.start("protein",infer.toArray(String[]::new));
                            Path f=work.resolve("proteins.prot.xml");
                            var s=ProphetXml.inspect(f);
                            if (!s.root().equals("protein_summary")) throw new IOException("Missing ProteinProphet result.");
                            if (s.proteins()==0) warnings.add("ProteinProphet inferred no proteins. Inspect the peptide probabilities and protein-stage log.");
                            summary.write(summaryRow("proteins.prot.xml",s));
                            Files.move(f,results.resolve("proteins.prot.xml"));
                        }
                    }
                    List<String> filter=new ArrayList<>(List.of("filter","--pepxml",validated.toString(),"--tag",decoy));
                    filter.addAll(filterOptions);
                    if (protein) filter.addAll(List.of("--protxml",results.resolve("proteins.prot.xml").toString()));
                    runner.start("filter",filter.toArray(String[]::new));
                    runner.start("report","report");
                    List<String> reports=new ArrayList<>(List.of("psm.tsv","peptide.tsv","ion.tsv"));
                    if(protein) reports.add("protein.tsv");
                    for(String name:reports) {
                        Path src=work.resolve(name);
                        if(!Files.isRegularFile(src) || Files.size(src)==0) throw new IOException("Missing original report "+name+". Inspect logs/report.log.");
                        Files.move(src,results.resolve(name));
                    }
                    try(var entries=Files.list(logs)) {
                        for(Path log:entries.sorted().toList()) try(var lines=Files.lines(log)) {
                            if(lines.anyMatch(line->{String s=line.toLowerCase(Locale.ROOT);return s.contains("warning") || s.contains("error:");}))
                                warnings.add("Review upstream messages in logs/"+log.getFileName()+" before interpreting results.");
                        }
                    }
                    warnings.add(REPORT_WARNING);
                    RegenieRuntime.verify(hashes);
                    Files.move(results,dir.resolve("results"));
                } catch(Exception failure) {
                    rc[0]=failure instanceof Missing?3:2;
                    warnings.add((rc[0]==3?"SKIPPED. ":"ERROR. ")+failure.getMessage());
                } finally {
                    try(var paths=Files.walk(work)) { for(Path p:paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(p); }
                }
                var records=new LinkedHashMap<String,String>();hashes.forEach((k,v)->records.put(k.toString(),v));
                manifest.put("input_sha256",records);
                manifest.put("analysis_status",rc[0]==3?"skipped":rc[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings");
                if(!warnings.isEmpty()) {
                    String text="WARNINGS AND REQUIRED ACTIONS\n\n"+String.join("\n",warnings)+"\n";
                    Files.writeString(dir.resolve("WARNINGS.md"),text);err.print(text);
                }
            });
            return rc[0];
        } catch(Exception failure) { err.println("ERROR. "+failure.getMessage());return 2; }
    }

    private static String track(Path file,Map<Path,String> hashes) throws IOException {
        if(!Files.isRegularFile(file)) throw new IOException("Missing input file "+file);
        String digest=hash(file); hashes.put(file,digest); return digest;
    }

    private static void auditDatabase(Path db,String decoy) throws IOException {
        boolean target=false,reverse=false;
        try(var in=Files.newBufferedReader(db)) {
            for(String s; (s=in.readLine())!=null;) {
                if(!s.startsWith(">")) continue;
                if(s.startsWith(">"+decoy)) reverse=true; else target=true;
                if(target && reverse) return;
            }
        }
        throw new IOException("Expected both targets and FASTA accessions starting with "+decoy+". Supply the search database and its correct decoy prefix.");
    }

    private static String summaryRow(String name,ProphetXml.Summary s) {
        return name+"\t"+s.runs().size()+"\t"+s.queries()+"\t"+s.hits()+"\t"+s.probabilities()+"\t"+s.groups()+"\t"+s.proteins()+"\n";
    }

    private static String runName(String path) {
        String normalized=path.replace('\\','/');
        return normalized.substring(normalized.lastIndexOf('/')+1);
    }

    private static List<Path> stageInputs(Path sheet,Path stage,Path results,Map<Path,String> hashes,List<String> warnings,List<List<String>> runNames) throws Exception {
        var staged=new ArrayList<Path>();var seen=new HashSet<Path>();var noSpectra=new ArrayList<String>();var runIds=new HashSet<String>();
        try(var in=Files.newBufferedReader(sheet);var map=Files.newBufferedWriter(results.resolve("inputs.tsv"))) {
            String header=in.readLine();boolean withSpectra="pepxml\tspectra".equals(header);
            if(!withSpectra && !"pepxml".equals(header)) throw new IOException("Expected pepxml and optional spectra in the input header.");
            map.write("staged\toriginal\toriginal_runs\tsearch_queries\tsearch_hits\n");
            for(String line;(line=in.readLine())!=null;) {
                String[] fields=line.split("\t",-1);
                if(fields.length!=(withSpectra?2:1) || fields[0].isBlank()) throw new IOException("Invalid input list row.");
                Path src=sheet.getParent().resolve(fields[0]).toRealPath();
                if(!seen.add(src)) throw new IOException("Duplicate input "+src);
                String sha=track(src,hashes);Path dest=stage.resolve("run"+(staged.size()+1)+".pepXML");
                Files.copy(src,dest);
                if(!hash(dest).equals(sha)) throw new IOException("Search input changed while staging.");
                var meta=ProphetXml.inspect(dest);
                if(!meta.root().equals("msms_pipeline_analysis") || meta.runs().isEmpty() || meta.hits()==0 || meta.peptideModel() || meta.otherValidation() || meta.probabilities()>0)
                    throw new IOException("Provide an original search pepXML with hits, before probability modeling: "+src);
                List<String> ids=meta.runs().stream().map(ProphetCli::runName).sorted().toList();
                for(String id:ids) if(id.isBlank() || !runIds.add(id))
                    throw new IOException("Missing or repeated run basename in the search files: "+id);
                runNames.add(ids);
                if(withSpectra && !fields[1].isBlank()) {
                    if(meta.runs().size()!=1) throw new IOException("A supplied spectrum file requires one run per input.");
                    Path spectrum=sheet.getParent().resolve(fields[1]).toRealPath();
                    String name=spectrum.getFileName().toString();
                    String base=meta.runs().get(0).replace('\\','/');base=base.substring(base.lastIndexOf('/')+1);
                    if(!Pattern.compile(Pattern.quote(base)+"\\.(mzML|mzXML)",Pattern.CASE_INSENSITIVE).matcher(name).matches())
                        throw new IOException("Spectrum basename must match the run declared in pepXML: "+base);
                    String spectrumHash=track(spectrum,hashes);Path target=stage.resolve(name);
                    if(!Files.exists(target)) Files.copy(spectrum,target);
                    if(!hash(target).equals(spectrumHash)) throw new IOException("Conflicting spectrum files named "+name);
                } else noSpectra.add(dest.getFileName().toString());
                staged.add(dest);
                map.write(dest.getFileName()+"\t"+src+"\t"+String.join(";",meta.runs())+"\t"+meta.queries()+"\t"+meta.hits()+"\n");
            }
        }
        if(staged.isEmpty()) throw new IOException("No search inputs.");
        if(!noSpectra.isEmpty()) warnings.add("No spectrum file supplied for "+String.join(", ",noSpectra)+". Verify that the search contains required scan information. Consult logs/peptide.log for unavailable source spectra.");
        return staged;
    }

    private record Runner(Path binary,Path directory,Path logs,int timeout) {
        void start(String stage,String... args) throws Exception {
            var cmd=new ArrayList<String>();cmd.add(binary.toString());cmd.addAll(List.of(args));
            Process proc=new ProcessBuilder(cmd).directory(directory.toFile()).redirectErrorStream(true)
                    .redirectOutput(logs.resolve(stage+".log").toFile()).start();
            try {
                if(!proc.waitFor(timeout,TimeUnit.MINUTES)) throw new IOException(stage+" timed out. Inspect logs/"+stage+".log.");
                if(proc.exitValue()!=0) throw new IOException(stage+" exited "+proc.exitValue()+". Inspect logs/"+stage+".log.");
            } finally {
                if(proc.isAlive()) { OwnedProcesses.descendants(proc).forEach(ProcessHandle::destroyForcibly);proc.destroyForcibly();proc.waitFor(); }
            }
        }
    }
}
