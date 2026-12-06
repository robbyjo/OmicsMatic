/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Legacy SnapATAC analysis and interoperability with the original R package. */
final class SnapAtacCli {
    private SnapAtacCli() {}
    static final String HELP="""
        snapatac extract (--snap-file F | --snap-rds F | --snap-rdata F) [--object-name NAME]
                 [--slot bmat|pmat] [--bin-size 5000] [--select-cells FILE] [--sample NAME] --out NEW
        snapatac binarize --matrix MTX --features TSV --cells TSV [--outlier-filter 0.001 | --already-binary true]
                 [--blacklist FILE --blacklist-coordinates source-closed|bed] [--exclude-chromosome REGEX]
                 [--coverage-quantile P] [--min-cell-bins N] --out NEW
        snapatac jaccard --matrix BINARY_MTX --features TSV --cells TSV [--reference-cells TSV] [--query-cells TSV] --out NEW
        snapatac diffusion --matrix BINARY_MTX --features TSV --cells TSV [--eigs 20] [--seed 10]
                 [--landmarks TSV --query-chunk 1000] [--neighbors K --knn-dims N] [--umap-dims N] --out NEW
        snapatac links --matrix BINARY_MTX --features TSV --cells TSV --expression TSV --windows TSV --out NEW
        snapatac links-r --matrix BINARY_MTX --features TSV --cells TSV --expression TSV --windows TSV --out NEW
        snapatac links-pairs --matrix BINARY_MTX --features TSV --cells TSV --expression TSV --pairs TSV --out NEW
        Matrix Market rows are features, columns are cells. Feature TSV: feature, chromosome, start, end, strand.
        Cell and selection tables have header cell. Coordinates are 1-based inclusive. See the workflow guide for
        original bin coverage and gene-window conventions. extract, diffusion and links-r use R with SnapATAC 1.0.0.
        Supply --rscript FILE or SNAPATAC_RSCRIPT and optionally --timeout-seconds N. Missing resources produce SKIP3.
        """;
    private static final Set<String> EXTERNAL=Set.of("extract","diffusion","links-r");
    private static final List<String> FILES=List.of("snap-file","snap-rds","snap-rdata","select-cells","matrix","features","cells","blacklist",
            "reference-cells","query-cells","landmarks","expression","windows","pairs");
    private static final Map<String,Set<String>> SPEC=Map.of(
            "extract",Set.of("snap-file","snap-rds","snap-rdata","object-name","slot","bin-size","select-cells","sample"),
            "binarize",Set.of("outlier-filter","already-binary","blacklist","blacklist-coordinates","exclude-chromosome","coverage-quantile","min-cell-bins"),
            "jaccard",Set.of("reference-cells","query-cells"),
            "diffusion",Set.of("eigs","seed","landmarks","query-chunk","neighbors","knn-dims","umap-dims"),
            "links",Set.of("expression","windows"),"links-r",Set.of("expression","windows"),"links-pairs",Set.of("expression","pairs"));
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String message){super(message);}}
    private static Map<String,String> parse(String op,String[] args) {
        if(!SPEC.containsKey(op))throw new IllegalArgumentException("Unknown operation "+op);
        Set<String> keys=new HashSet<>(SPEC.get(op));keys.add("out");
        if(!op.equals("extract"))keys.addAll(List.of("matrix","features","cells"));
        if(EXTERNAL.contains(op))keys.addAll(List.of("rscript","timeout-seconds"));
        return FollowupSupport.options(args,keys);
    }
    private static void validate(String op,Map<String,String> o) throws IOException {
        if(op.equals("extract")) {
            if(List.of("snap-file","snap-rds","snap-rdata").stream().filter(o::containsKey).count()!=1)
                throw new IOException("Choose one source: --snap-file, --snap-rds or --snap-rdata.");
            if(!Set.of("bmat","pmat").contains(o.getOrDefault("slot","bmat")))throw new IOException("--slot accepts bmat or pmat.");
            if(o.containsKey("object-name") && !o.containsKey("snap-rdata"))throw new IOException("--object-name selects an object in --snap-rdata.");
            if(o.containsKey("sample") && !o.containsKey("snap-file"))throw new IOException("--sample is the sample name assigned by createSnap to --snap-file.");
            if(o.containsKey("bin-size") && (!o.containsKey("snap-file")||o.getOrDefault("slot","bmat").equals("pmat")))
                throw new IOException("--bin-size selects a bin resolution stored in a .snap file.");
        } else {
            for(String key:List.of("matrix","features","cells"))FollowupSupport.required(o,key);
        }
        if(op.startsWith("links")) {
            FollowupSupport.required(o,"expression");FollowupSupport.required(o,op.equals("links-pairs")?"pairs":"windows");
        }
        if(o.containsKey("knn-dims")&&!o.containsKey("neighbors"))throw new IOException("--knn-dims requires --neighbors.");
        if(o.containsKey("query-chunk")&&!o.containsKey("landmarks"))throw new IOException("--query-chunk requires --landmarks.");
        for(String key:List.of("bin-size","eigs","query-chunk","neighbors","knn-dims","umap-dims","timeout-seconds"))
            if(o.containsKey(key))FollowupSupport.integer(o,key,1,1,Integer.MAX_VALUE);
        if(o.containsKey("seed"))FollowupSupport.integer(o,"seed",10,0,Integer.MAX_VALUE);
    }
    private static Map<String,String> hashes(Map<String,String> opts) throws IOException {
        Map<String,String> hashes=new LinkedHashMap<>();
        for(String key:FILES)if(opts.containsKey(key)) {
            Path p=Path.of(opts.get(key));
            if(!Files.exists(p))throw new NoSuchFileException(p.toString());
            if(!Files.isRegularFile(p))throw new IOException("Expected a regular file for --"+key+": "+p);
            hashes.put(key,FollowupSupport.hash(p));
        }
        return hashes;
    }
    private static String tail(Path log) throws IOException {
        ArrayDeque<String> last=new ArrayDeque<>();
        try(var in=Files.newBufferedReader(log)) {for(String s;(s=in.readLine())!=null;){if(last.size()==5)last.removeFirst();last.add(s);}}
        return String.join(" ",last);
    }
    private static void external(String op,Map<String,String> opts,Path work,Path stage,Map<String,Object> manifest) throws Exception {
        Path driver=stage.resolve("snapatac-driver.R");
        String runtime=opts.getOrDefault("rscript",System.getenv().getOrDefault("SNAPATAC_RSCRIPT","Rscript"));
        if(runtime.isBlank())throw new Unavailable("Set --rscript to an Rscript with SnapATAC 1.0.0 installed.");
        try(var in=SnapAtacCli.class.getResourceAsStream("/org/jlinalg/omics/snapatac/legacy.R")){
            if(in==null)throw new IOException("Rebuild the JAR with the SnapATAC R driver resource.");Files.copy(in,driver);
        }
        Path stdout=stage.resolve("R-stdout.log"),stderr=stage.resolve("R-stderr.log");
        try {
            List<String> cmd=new ArrayList<>(List.of(FollowupSupport.executable(runtime),"--vanilla",driver.toString(),op,work.toString()));
            for(var e:opts.entrySet())if(!Set.of("out","rscript","timeout-seconds").contains(e.getKey())){
                cmd.add(e.getKey());cmd.add(FILES.contains(e.getKey())?Path.of(e.getValue()).toAbsolutePath().normalize().toString():e.getValue());
            }
            manifest.put("original_command",cmd);manifest.put("driver_sha256",FollowupSupport.hash(driver));
            Process child;
            try {child=new ProcessBuilder(cmd).directory(stage.toFile()).redirectOutput(stdout.toFile()).redirectError(stderr.toFile()).start();}
            catch(IOException failure){throw new Unavailable("Cannot start "+runtime+". Install R and SnapATAC 1.0.0 or set --rscript. "+failure.getMessage());}
            try {
                child.getOutputStream().close();
                if(opts.containsKey("timeout-seconds")) {
                    if(!child.waitFor(Integer.parseInt(opts.get("timeout-seconds")),TimeUnit.SECONDS))throw new IOException("Original R analysis exceeded its timeout. Inspect R-stderr.log or increase --timeout-seconds.");
                } else child.waitFor();
            } finally {
                if(child.isAlive()){OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);child.destroyForcibly().onExit().join();}
            }
            int code=child.exitValue();manifest.put("original_exit_code",code);
            if(code==3)throw new Unavailable(tail(stderr));
            if(code!=0)throw new IOException("Original SnapATAC exited "+code+". "+tail(stderr));
            List<String> required=new ArrayList<>(switch(op){
                case "extract" -> List.of("matrix.mtx","features.tsv","cells.tsv");case "diffusion" -> List.of("diffusion.tsv","landmarks.tsv","regression.tsv","eigenvalues.tsv");default -> List.of("links.tsv");});
            if(opts.containsKey("neighbors"))required.add("neighbors.tsv");
            if(opts.containsKey("umap-dims"))required.add("umap.tsv");
            required.add("R-session.txt");
            for(String name:required)if(!Files.isRegularFile(work.resolve(name))||Files.size(work.resolve(name))==0)throw new IOException("Original R output missing: "+name);
        } finally {Files.deleteIfExists(driver);}
    }
    private static void delete(Path root) throws IOException {
        if(Files.exists(root))try(var tree=Files.walk(root)){for(Path f:tree.sorted(Comparator.reverseOrder()).toList())Files.delete(f);}
    }
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || args.length==1&&Set.of("--help","-h","help").contains(args[0])){out.print(HELP);return 0;}
        String op=args[0];
        try {
            var opts=parse(op,Arrays.copyOfRange(args,1,args.length)); int[] code={0};
            FollowupSupport.externalTransaction(opts,"snapatac-"+op,(stage,manifest)->{
                Path work=Files.createDirectory(stage.resolve("work"));List<Path> published=new ArrayList<>();String warnings="";
                try {
                    validate(op,opts);var before=hashes(opts);manifest.put("scientific_input_sha256",before);
                    switch(op) {
                        case "binarize" -> SnapAtacBins.binarize(opts,work);
                        case "jaccard" -> SnapAtacBins.jaccard(opts,work);
                        case "links" -> SnapAtacLinks.write(opts,work);
                        case "links-pairs" -> SnapAtacLinks.writePairs(opts,work);
                        default -> external(op,opts,work,stage,manifest);
                    }
                    if(!before.equals(hashes(opts)))throw new IOException("An input changed during analysis.");
                    for(String name:List.of("links-warning.txt","jaccard-warning.txt","R-warnings.txt","bin-warning.txt"))
                        if(Files.exists(work.resolve(name)))warnings+=Files.readString(work.resolve(name))+"\n";
                    try(var children=Files.list(work)){
                        for(Path f:children.toList()){Path target=stage.resolve(f.getFileName());Files.move(f,target);published.add(target);}
                    }
                } catch(Unavailable|NoSuchFileException missing) {
                    code[0]=3;warnings="SKIP3. "+missing.getMessage()+" Supply the missing input or runtime and rerun in a new output directory.\n";
                } catch(Exception failure) {
                    code[0]=2;warnings="FAIL2. "+failure.getMessage()+". Check the input tables, selected axes and original diagnostics before retrying in a new output directory.\n";
                } finally {
                    if(code[0]!=0)for(Path p:published)delete(p);delete(work);
                }
                String status=code[0]==3?"skipped":code[0]==2?"failed":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",status);Files.writeString(stage.resolve("analysis-status.json"),"{\"status\":\""+status+"\",\"exit_code\":"+code[0]+"}\n");
                if(!warnings.isEmpty())Files.writeString(stage.resolve("WARNINGS.md"),"# SnapATAC "+status+"\n\n"+warnings);
            });
            Path warning=Path.of(opts.get("out")).resolve("WARNINGS.md");if(Files.exists(warning))err.print(Files.readString(warning));
            if(code[0]==0)out.println("Wrote SnapATAC "+op+" results to "+opts.get("out"));return code[0];
        } catch(Exception failure){err.println("FAIL2. "+failure.getMessage()+". Check snapatac --help and choose a new output directory.");return 2;}
    }
}
