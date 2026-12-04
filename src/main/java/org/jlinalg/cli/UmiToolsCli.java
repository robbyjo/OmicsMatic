/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class UmiToolsCli {
    private UmiToolsCli() { }
    private static final String HELP = """
        umi-tools --method collapse --counts pooled.tsv --network cluster|directional|adjacency --distance N --out NEW
          Use --engine native for connected components (cluster), or --engine upstream --python PYTHON for any network.
          Supply a barcode/count TSV of observed UMIs. The P134 study specified distance 3 but omitted the network rule.
        umi-tools --method dedup --bam sorted.bam --python PYTHON --out NEW
          [--umi-source read_id|tag|umis --umi-tag RX --umi-separator _ --paired true --seed 123]
          [--unpaired-reads use|discard --chimeric-pairs use|discard --unmapped-reads use|discard]
        umi-tools --method count --bam annotated.bam --gene-tag XF --python PYTHON --out NEW
          [--per-cell true --cell-tag CB --assigned-tag XT --skip-tags-regex PATTERN]
          BAM operations use original UMI-tools 1.0.1, require a coordinate-sorted indexed BAM,
          and accept --network directional|cluster|adjacency|unique|percentile and --distance N.
        Exit 3 indicates a skipped runtime. Inspect WARNINGS.md and the upstream log.
        """;
    private static final Set<String> COMMON = Set.of("method","out","engine","network","distance","python","timeout");
    private static final Set<String> BAM = Set.of("bam","umi-source","umi-tag","umi-separator","paired","unpaired-reads","chimeric-pairs","unmapped-reads","seed");
    private static final Set<String> GENE = Set.of("gene-tag","per-cell","cell-tag","assigned-tag","skip-tags-regex");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            Set<String> allowed = new HashSet<>(COMMON);
            allowed.addAll(BAM); allowed.addAll(GENE); allowed.add("counts");
            var o = options(args, allowed);
            String method = required(o,"method");
            boolean collapse = method.equals("collapse"), count = method.equals("count");
            if (!collapse && !count && !method.equals("dedup")) throw new IOException("Select collapse, dedup or count");
            Set<String> applicable = new HashSet<>(COMMON);
            if (collapse) applicable.add("counts"); else applicable.addAll(BAM);
            if (count) applicable.addAll(GENE);
            if (!applicable.containsAll(o.keySet())) throw new IOException("Option does not apply to "+method+". See umi-tools --help");
            String network = collapse ? required(o,"network") : o.getOrDefault("network","directional");
            String engine = o.getOrDefault("engine",collapse && network.equals("cluster") ? "native" : "upstream");
            int distance = collapse ? Integer.parseInt(required(o,"distance")) : integer(o,"distance",1,0,Integer.MAX_VALUE);
            if (distance < 0) throw new IOException("Distance must be nonnegative");
            if (engine.equals("native")) {
                if (!collapse || !network.equals("cluster") || o.containsKey("python"))
                    throw new IOException("Native grouping requires collapse with --network cluster");
                return NativeToolSupport.run(o,"umi-tools-collapse",(dir,manifest)->{
                    Path input = Path.of(required(o,"counts")).toRealPath();
                    String original = hash(input);
                    UmiBarcodeGroups.run(input, dir.resolve("groups.tsv"), distance);
                    if (!original.equals(hash(input))) throw new IOException("Barcode input changed during analysis");
                    manifest.put("representative_ties","Lexicographically smallest highest-count barcode. tied_maxima reports multiplicity.");
                },out,err);
            }
            if (!engine.equals("upstream")) throw new IOException("Select native or upstream");
            int[] result = {0};
            externalTransaction(o,"umi-tools-"+method,(dir,manifest)->{
                Path marker = dir.resolve("runtime-unavailable.txt");
                try {
                    Path python = o.containsKey("python") ? Path.of(o.get("python")).toAbsolutePath()
                        : Path.of(System.getProperty("user.home"),".local/opt/omicsmatic/umi-tools/1.0.1/bin/python");
                    if (!Files.isRegularFile(python) || !Files.isExecutable(python)) {
                        Files.writeString(marker,"Python runtime missing at "+python);
                        throw new IOException("Python runtime unavailable");
                    }
                    Path input = Path.of(required(o,collapse?"counts":"bam")).toRealPath();
                    Map<Path,String> hashes = new LinkedHashMap<>(); hashes.put(input,hash(input));
                    if (!collapse) {
                        for (Path index : List.of(Path.of(input+".bai"),Path.of(input+".csi"),
                                input.resolveSibling(input.getFileName().toString().replaceFirst("(?i)\\.bam$",".bai"))))
                            if (!index.equals(input) && Files.isRegularFile(index)) hashes.put(index,hash(index));
                        if (hashes.size()==1) throw new IOException("Missing BAM index. Coordinate-sort and index the input before retrying.");
                    }
                    Path driver = dir.resolve("umi_driver.py");
                    try (var resource = UmiToolsCli.class.getResourceAsStream("umi_driver.py")) {
                        if (resource==null) throw new IOException("Packaged UMI driver missing");
                        Files.copy(resource,driver);
                    }
                    List<String> command = new ArrayList<>(List.of(python.toString(),"-I",driver.toString(),
                        method,input.toString(),network,Integer.toString(distance)));
                    for (String key : List.of("umi-source","umi-tag","umi-separator","paired","unpaired-reads","chimeric-pairs","unmapped-reads","seed","gene-tag","per-cell","cell-tag","assigned-tag","skip-tags-regex"))
                        if (o.containsKey(key)) command.add("--"+key+"="+o.get(key));
                    process(command,dir,integer(o,"timeout",3600,1,86400));
                    RegenieRuntime.verify(hashes);
                    Map<String,String> inputs = new TreeMap<>();
                    hashes.forEach((path,digest)->inputs.put(path.toString(),digest));
                    manifest.put("input_sha256",inputs);
                    boolean warn = Files.isRegularFile(dir.resolve("WARNINGS.md"));
                    if (warn) err.println(Files.readString(dir.resolve("WARNINGS.md")));
                    manifest.put("analysis_status",warn?"completed-with-warnings":"completed");
                    manifest.put("result_admitted",true);
                    out.println("UMI-tools results: "+o.get("out"));
                } catch (Exception ex) {
                    boolean missing = Files.isRegularFile(marker);
                    String detail = missing ? Files.readString(marker) : String.valueOf(ex.getMessage());
                    NativeToolSupport.quarantine(dir);
                    result[0] = missing ? 3 : 2;
                    String message = (missing?"SKIPPED ANALYSIS. ":"UMI-TOOLS FAILED. ")+detail+"\n"+
                        (missing?"Install UMI-tools 1.0.1 and its dependencies in a private environment. Set --python to its interpreter.":
                            "Inspect the input, options and partial/external.log, then retry in a new output directory.");
                    Files.writeString(dir.resolve("WARNINGS.md"),message+"\n");
                    manifest.put("analysis_status",missing?"skipped-dependency-unavailable":"failed");
                    manifest.put("result_admitted",false);err.println(message);
                }
            });
            return result[0];
        } catch (Exception ex) { err.println("UMI-TOOLS FAILED. "+ex.getMessage()); return 2; }
    }
}
