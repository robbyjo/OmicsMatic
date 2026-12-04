/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.splicing.RmatsResults;
import static org.jlinalg.cli.FollowupSupport.*;

final class RmatsFitCli {
    private RmatsFitCli() {}
    private static final Set<String> COMMON=Set.of("method","out","max-p","min-abs-dpsi");
    private static final Set<String> FIT=Set.of("runtime","samples","group1","group2","gtf","layout","read-length",
        "strand","stat-threads","cstat","variable-read-length","allow-clipping","novel-splice-sites","timeout");
    private static final Set<String> SELECT=Set.of("tables","group1-size","group2-size");
    private static final String HELP="""
        rmats --method fit --samples samples.tsv --group1 A --group2 B --gtf genes.gtf
              --layout paired|single --read-length N --strand fr-unstranded|fr-firststrand|fr-secondstrand --out NEW
          [--runtime PREFIX] [--stat-threads N] [--cstat 0.0001] [--timeout SECONDS]
          [--variable-read-length true] [--allow-clipping true] [--novel-splice-sites true]
          Runs original Linux rMATS 4.1.2 using its unpaired-group model. Library layout is independent of group pairing.
          Supply one distinct biological sample per row with tab-separated sample, group, bam columns.
        rmats --method select --tables tables.tsv --group1-size N --group2-size N --out NEW
          Java selection for all five event types in both modes. Table manifest columns: event, mode, path.
        Both methods accept --max-p and --min-abs-dpsi (defaults 0.05 and 0.05, as reported in P027).
        A missing runtime skips fitting with exit 3. Input or upstream failures exit 2. See WARNINGS.md.
        """;
    private record Cohort(List<String> first,List<String> second) {}
    private static Cohort samples(Path sheet,String group1,String group2,Map<Path,String> hashes) throws IOException {
        if (group1.equals(group2)) throw new IOException("Select two different groups");
        var first=new ArrayList<String>(); var second=new ArrayList<String>();
        Set<String> ids=new HashSet<>(); Set<Path> paths=new HashSet<>();
        try (var reader=Files.newBufferedReader(sheet)) {
            if (!"sample\tgroup\tbam".equals(reader.readLine())) throw new IOException("Expected sample, group, bam TSV header");
            for(String line; (line=reader.readLine())!=null;) {
                String[] row=line.split("\t",-1);
                if (row.length!=3 || row[0].isBlank() || row[2].isBlank() || !ids.add(row[0]))
                    throw new IOException("Invalid sample or duplicate biological sample ID");
                Path bam=sheet.getParent().resolve(row[2]).toRealPath();
                if (!paths.add(bam) || bam.toString().contains(",") || bam.toString().contains("\n") || bam.toString().contains("\r"))
                    throw new IOException("Repeated BAM or path incompatible with rMATS group lists: "+bam);
                if (row[1].equals(group1)) first.add(bam.toString());
                else if (row[1].equals(group2)) second.add(bam.toString());
                else throw new IOException("Unexpected group "+row[1]+". Supply a two-group sample sheet.");
                hashes.put(bam,hash(bam));
            }
        }
        if (first.isEmpty() || second.isEmpty()) throw new IOException("Each group must contain at least one biological sample");
        return new Cohort(first,second);
    }
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {out.print(HELP);return 0;}
        try {
            var all=new HashSet<>(COMMON);all.addAll(FIT);all.addAll(SELECT);
            var o=options(args,all);
            String method=required(o,"method");
            if (!Set.of("fit","select").contains(method)) throw new IOException("Choose fit or select");
            boolean fit=method.equals("fit");
            var applicable=new HashSet<>(COMMON);applicable.addAll(fit?FIT:SELECT);
            if (!applicable.containsAll(o.keySet())) throw new IOException("Option does not apply to "+method);
            int[] code={0};
            externalTransaction(o,"rmats-"+method,(dir,manifest)->{
                Path marker=dir.resolve("runtime-unavailable.txt");
                try {
                    Map<Path,String> hashes=new LinkedHashMap<>();
                    var threshold=new RmatsResults.Threshold(new BigDecimal(o.getOrDefault("max-p","0.05")),
                                                              new BigDecimal(o.getOrDefault("min-abs-dpsi","0.05")));
                    int n1,n2;
                    Map<RmatsEventTables.Key,Path> tables;
                    if (fit) {
                        Path prefix=Path.of(o.getOrDefault("runtime",System.getProperty("user.home")+"/.local/opt/omicsmatic/rmats/4.1.2")).toAbsolutePath();
                        Path python=prefix.resolve("bin/python");
                        if (!Files.isExecutable(python) || !Files.isRegularFile(prefix.resolve("bin/rmats.py"))) {
                            Files.writeString(marker,"rMATS 4.1.2 is unavailable at "+prefix); throw new IOException("Missing runtime");
                        }
                        Path sheet=Path.of(required(o,"samples")).toRealPath(),gtf=Path.of(required(o,"gtf")).toRealPath();
                        hashes.put(sheet,hash(sheet));hashes.put(gtf,hash(gtf));
                        var cohort=samples(sheet,required(o,"group1"),required(o,"group2"),hashes);
                        n1=cohort.first.size();n2=cohort.second.size();
                        Files.writeString(dir.resolve("b1.txt"),String.join(",",cohort.first)+"\n");
                        Files.writeString(dir.resolve("b2.txt"),String.join(",",cohort.second)+"\n");
                        String layout=required(o,"layout"),strand=required(o,"strand");
                        if (!Set.of("paired","single").contains(layout) || !Set.of("fr-firststrand","fr-secondstrand","fr-unstranded").contains(strand))
                            throw new IOException("Specify a supported read layout and library strand");
                        int length=Integer.parseInt(required(o,"read-length"));
                        double cstat=number(o,"cstat",0.0001);
                        if (length<2 || !(cstat>=0 && cstat<1)) throw new IOException("Read length must exceed one and cstat must lie in [0,1)");
                        try (var src=RmatsFitCli.class.getResourceAsStream("rmats_fit.py")) {
                            if (src==null) throw new IOException("Packaged rMATS driver missing");
                            Files.copy(src,dir.resolve("rmats_fit.py"));
                        }
                        var cmd=new ArrayList<>(List.of(python.toString(),"-I","rmats_fit.py",prefix.toString(),gtf.toString(),layout,
                            Integer.toString(length),strand,Double.toString(cstat),Integer.toString(integer(o,"stat-threads",1,1,256))));
                        for (var pair:Map.of("allow-clipping","--allow-clipping","variable-read-length","--variable-read-length","novel-splice-sites","--novelSS").entrySet()) {
                            String value=o.getOrDefault(pair.getKey(),"false");
                            if (!Set.of("true","false").contains(value)) throw new IOException("Specify true or false for --"+pair.getKey());
                            if (value.equals("true")) cmd.add(pair.getValue());
                        }
                        process(cmd,dir,integer(o,"timeout",21600,1,Integer.MAX_VALUE));
                        if (!Files.isRegularFile(dir.resolve("read-outcomes.tsv"))) throw new IOException("Missing per-sample read audit");
                        manifest.put("runtime","rMATS v4.1.2"); manifest.put("preparation_threads",1);
                        tables=RmatsEventTables.original(dir.resolve("results"));
                    } else {
                        Path sheet=Path.of(required(o,"tables")).toRealPath();
                        hashes.put(sheet,hash(sheet)); tables=RmatsEventTables.manifest(sheet);
                        for (var path:tables.values()) hashes.put(path,hash(path));
                        n1=Integer.parseInt(required(o,"group1-size"));n2=Integer.parseInt(required(o,"group2-size"));
                    }
                    var warnings=RmatsEventTables.select(dir,tables,new RmatsResults.Limits(Integer.MAX_VALUE,1048576,n1,n2),threshold);
                    RegenieRuntime.verify(hashes);
                    var provenance=new TreeMap<String,String>();
                    hashes.forEach((path,digest)->provenance.put(path.toString(),digest));
                    manifest.put("input_sha256",provenance);
                    manifest.put("group_sizes",List.of(n1,n2));
                    manifest.put("maximum_raw_p_exclusive",threshold.maximumRawP().toString());
                    manifest.put("minimum_abs_delta_psi_inclusive",threshold.minimumAbsolutePsi().toString());
                    if (n1==1 || n2==1) warnings.add("At least one group has one biological replicate. Review the statistical interpretation.");
                    if (!warnings.isEmpty()) {
                        String message=String.join("\n",warnings)+"\n";
                        Files.writeString(dir.resolve("WARNINGS.md"),message);err.print(message);
                    }
                    manifest.put("analysis_status",warnings.isEmpty()?"completed":"completed-with-warnings");
                    manifest.put("result_admitted",true);out.println("rMATS results: "+o.get("out"));
                } catch (Exception ex) {
                    boolean skip=Files.isRegularFile(marker);
                    String detail=skip?Files.readString(marker):String.valueOf(ex.getMessage());
                    NativeToolSupport.quarantine(dir);code[0]=skip?3:2;
                    String action=skip?"Install rMATS 4.1.2 in a private Linux environment, then provide --runtime PREFIX.":
                        "Inspect the input files, group order, read settings and partial/external.log when present. Retry in a new output directory.";
                    String warning=(skip?"SKIPPED ANALYSIS. ":"RMATS FAILED. ")+detail+"\n"+action+"\n";
                    Files.writeString(dir.resolve("WARNINGS.md"),warning);err.print(warning);
                    manifest.put("analysis_status",skip?"skipped-dependency-unavailable":"failed");manifest.put("result_admitted",false);
                }
            });return code[0];
        } catch (Exception ex) {err.println("RMATS FAILED. "+ex.getMessage());return 2;}
    }
}
