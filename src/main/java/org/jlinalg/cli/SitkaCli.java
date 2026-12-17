/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.util.*;
import java.util.regex.*;
import java.util.zip.ZipFile;
import org.apache.commons.csv.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R007. Integer copy numbers, binary changepoints, upstream posterior and cell-only trees. */
final class SitkaCli {
    private SitkaCli() {}
    private static final String REVISION="14ef16cb4fb695ef22fc98482c654c5ce555e539";
    private static final String MODEL="e6d9ef9be7756d7aed07f739b6b7d2c6b92bc86273f613b529e491f05a6e33f0";
    private static final Pattern NAME=Pattern.compile("[a-zA-Z0-9_.-]+");
    private static final Pattern BIN=Pattern.compile("([1-9]|1[0-9]|2[0-2]|X|Y)_([0-9]+)_([0-9]+)");
    private static final List<String> HEADER=List.of("cells","loci","tipInclusionProbabilities");

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    sitka convert --input counts.csv --out NEW
                    sitka process --input binary.csv --tree raw.newick --out NEW
                    sitka infer --input binary.csv --profile study|tutorial --java FILE --lib DIR --out NEW
                        [--scans N] [--chains N] [--seed N] [--heap-mb 1400] [--timeout-seconds 86400]
                    Counts have a leading bin column (chromosome_start_end) and integer cell columns.
                    Binary CSV has cells,loci,tipInclusionProbabilities with one 0 or 1 per cell and locus.
                    Study starts with the supplied binary matrix. Tutorial adds jitter correction and filtering.
                    Infer requires a private Java 8 and Sitka build/install/nowellpack/lib. See docs/literature/sitka.md.
                    SKIP3 restore missing inputs or runtime. FAIL2 inspect input, backend and tree errors.""");
            return 0;
        }
        try {
            Set<String> keys=switch(args[0]) {
                case "convert" -> Set.of("input","out");
                case "process" -> Set.of("input","tree","out");
                case "infer" -> Set.of("input","out","profile","java","lib","scans","chains","seed",
                        "heap-mb","timeout-seconds");
                default -> throw new IOException("Select convert, infer or process");
            };
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("sitka",args[0],opt,out,err,(dir,m,w)->{
                var source=input(opt,"input");
                m.put("input_sha256",source.sha256());
                if (args[0].equals("convert")) convert(source.path(),dir,m,w);
                else if (args[0].equals("process")) {
                    var tree=input(opt,"tree");
                    processTree(matrix(source.path(),true),tree.path(),dir,m,w);
                    tree.check();
                    m.put("raw_tree_sha256",tree.sha256());
                } else infer(source.path(),dir,opt,m,w);
                source.check();
            });
        } catch(Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See sitka --help.");
            return 2;
        }
    }

    static String bare(String value,String prefix) throws IOException {
        String id=value.startsWith(prefix)?value.substring(prefix.length()):value;
        if (!NAME.matcher(id).matches() || id.contains(prefix))
            throw new IOException("Invalid or ambiguous "+prefix+" identifier "+value);
        return id;
    }
    record Bin(int chr,long start,long end,String name,int[] values) {}
    static Bin bin(String name,int[] values) throws IOException {
        var m=BIN.matcher(name);
        if (!m.matches()) throw new IOException("Expected chromosome_start_end, got "+name);
        int chr=switch(m.group(1)) {case "X"->23;case "Y"->24;default->Integer.parseInt(m.group(1));};
        long start=Long.parseLong(m.group(2)),end=Long.parseLong(m.group(3));
        if (start>end) throw new IOException("Reversed bin "+name);
        return new Bin(chr,start,end,name,values);
    }
    private static void convert(Path source,Path dir,Map<String,Object> manifest,List<String> warnings) throws Exception {
        List<Bin> bins=new ArrayList<>();
        List<String> cells;
        try (var input=CSVFormat.DEFAULT.parse(FollowupSupport.textReader(source))) {
            var it=input.iterator();
            if(!it.hasNext()) throw new IOException("Missing count header");
            var head=it.next().toList();
            if (head.size()<3) throw new IOException("Supply a bin column and at least two cells");
            cells=head.subList(1,head.size());
            Set<String> unique=new HashSet<>();
            for (String cell:cells) if (!unique.add(bare(cell,"cell_"))) throw new IOException("Duplicate cell "+cell);
            while (it.hasNext()) {
                var row=it.next();
                if (row.size()!=head.size()) throw new IOException("Check width at row "+row.getRecordNumber());
                int[] v=new int[cells.size()];
                for (int j=0;j<v.length;j++) {
                    String x=row.get(j+1);
                    if (!x.matches("[0-9]+")) throw new IOException("Supply nonnegative integer counts at row "+row.getRecordNumber());
                    v[j]=Integer.parseInt(x);
                }
                bins.add(bin(row.get(0),v));
            }
        }
        bins.sort(Comparator.comparingInt(Bin::chr).thenComparingLong(Bin::start));
        List<Integer> positions=new ArrayList<>();
        for (int i=1;i<bins.size();i++) {
            Bin a=bins.get(i-1),b=bins.get(i);
            if (a.chr()!=b.chr()) continue;
            long step=b.start()-a.start();
            if (step<500000 || a.end()>b.start()) throw new IOException("Check overlapping or short intervals near "+a.name());
            if (step==500000) positions.add(i-1);
        }
        if (positions.isEmpty()) throw new IOException("No within-chromosome bin starts exactly 500000 bases apart");
        try (var out=CSVFormat.DEFAULT.print(Files.newBufferedWriter(dir.resolve("binary.csv")))) {
            out.printRecord(HEADER);
            for (int j=0;j<cells.size();j++) for (int i:positions)
                out.printRecord(cells.get(j),bins.get(i).name(),bins.get(i).values()[j]==bins.get(i+1).values()[j]?0:1);
        }
        manifest.put("cells",cells.size());
        manifest.put("adjacent_pairs",positions.size());
        int omitted=bins.size()-1-positions.size();
        if (omitted>0) warnings.add("Skipped "+omitted+" chromosome boundaries or gaps. Check 500000-base bin starts.");
    }

    record Shape(Set<String> cells,Set<String> loci) {}
    static Shape matrix(Path path,boolean binary) throws IOException {
        Map<String,Integer> loci=new LinkedHashMap<>();
        Map<String,String> cellNames=new LinkedHashMap<>(),locusNames=new LinkedHashMap<>();
        Map<String,BitSet> seen=new LinkedHashMap<>();
        try (var parser=CSVFormat.DEFAULT.builder().setHeader().setSkipHeaderRecord(true).get()
                .parse(FollowupSupport.textReader(path))) {
            if (!parser.getHeaderNames().equals(HEADER)) throw new IOException("Expected columns "+HEADER);
            for (var row:parser) {
                String a=field(row,"cells"),b=field(row,"loci");
                String cell=bare(a,"cell_"),locus=bare(b,"locus_");
                if (!a.equals(cellNames.computeIfAbsent(cell,k->a)) || !b.equals(locusNames.computeIfAbsent(locus,k->b)))
                    throw new IOException("Ambiguous cell_ or locus_ prefix. Use consistent identifiers");
                int i=loci.computeIfAbsent(locus,k->loci.size());
                BitSet bits=seen.computeIfAbsent(cell,k->new BitSet());
                if (bits.get(i)) throw new IOException("Duplicate cell/locus combination at row "+row.getRecordNumber());
                bits.set(i);
                double p=number(field(row,"tipInclusionProbabilities"),"tip inclusion probability");
                if (p<0 || p>1 || (binary && p!=0 && p!=1))
                    throw new IOException("Check "+(binary?"binary values":"probabilities")+" at row "+row.getRecordNumber());
            }
        }
        if (seen.size()<2 || loci.isEmpty()) throw new IOException("Need at least two cells and one locus");
        for (var v:seen.values()) if (v.cardinality()!=loci.size()) throw new IOException("Incomplete cell-by-locus matrix");
        return new Shape(cellNames.keySet(),loci.keySet());
    }

    private static final class Node {
        final List<Node> children=new ArrayList<>();
        String name;
        boolean keep;
    }
    record Render(String newick,int retained) {}
    // Keep unary locus nodes. A collapse would change the distances used by the figure scripts.
    static Render render(Shape shape,String text) throws IOException {
        String s=text.strip();
        if (!s.startsWith("(") || !s.endsWith(");")) throw new IOException("Expected a raw Sitka tree with an unnamed root");
        Deque<Node> stack=new ArrayDeque<>();
        Set<String> cells=new HashSet<>(),loci=new HashSet<>();
        Node root=null;
        int i=0,kept=0;
        boolean needChild=true;
        while (i<s.length()-1) {
            char c=s.charAt(i);
            if (c=='(') {
                if (!needChild) throw new IOException("Missing comma before subtree");
                stack.push(new Node());
                i++;
                continue;
            }
            if (stack.isEmpty()) throw new IOException("Extra root or trailing tree content");
            if (c==',') {
                if (needChild) throw new IOException("Empty child");
                needChild=true;
                i++;
                continue;
            }
            boolean internal=c==')';
            if (needChild==internal) throw new IOException("Missing child or separator");
            Node n=internal?stack.pop():new Node();
            if (internal) i++;
            if (stack.isEmpty()) {
                if (!internal || i!=s.length()-1) throw new IOException("Unexpected root label or extra subtree");
                root=n;
                break;
            }
            int start=i;
            while (i<s.length() && ",);(".indexOf(s.charAt(i))<0) i++;
            String raw=s.substring(start,i);
            if (raw.startsWith("cell_") && !internal) {
                n.name=bare(raw,"cell_");
                if (!cells.add(n.name)) throw new IOException("Repeated cell tip");
                n.keep=true;
            } else if (raw.startsWith("locus_")) {
                n.name=bare(raw,"locus_");
                if (!loci.add(n.name)) throw new IOException("Repeated locus node");
                n.keep=!n.children.isEmpty();
                if (n.keep) kept++;
            } else throw new IOException("Expected a cell_ tip or locus_ node. Check the unprocessed tree");
            if (n.keep) stack.peek().children.add(n);
            needChild=false;
        }
        if (root==null || !cells.equals(shape.cells()) || !loci.equals(shape.loci()))
            throw new IOException("Raw tree does not cover exactly the supplied cells and loci");
        StringBuilder tree=new StringBuilder();
        Deque<Object> pending=new ArrayDeque<>();
        pending.push(root);
        while (!pending.isEmpty()) {
            Object e=pending.pop();
            if (e instanceof String token) { tree.append(token); continue; }
            Node node=(Node)e;
            if (node.children.isEmpty()) { tree.append(node.name).append(":1"); continue; }
            tree.append('(');
            pending.push(node==root?");":")"+node.name+":1");
            for (int j=node.children.size()-1;j>=0;j--) {
                pending.push(node.children.get(j));
                if (j>0) pending.push(",");
            }
        }
        return new Render(tree.toString(),kept);
    }

    private static void processTree(Shape shape,Path raw,Path dir,Map<String,Object> m,List<String> warnings)
            throws IOException {
        Render result=render(shape,Files.readString(raw));
        Files.writeString(dir.resolve("processed.newick"),result.newick()+"\n");
        m.put("cells",shape.cells().size());
        m.put("loci",shape.loci().size());
        m.put("retained_locus_nodes",result.retained());
        m.put("pruned_locus_nodes",shape.loci().size()-result.retained());
        warnings.add("Study processing assigns unit lengths including cell tips. Preserve unary nodes. These lengths are not elapsed time.");
    }

    static void checkRuntime(Path java,Path lib,Map<String,Object> m) throws IOException {
        if (!Files.isRegularFile(java) || !Files.isExecutable(java))
            throw new VariantScoreAnalysis.Unavailable("Point --java to a private Java 8 executable");
        Path jar=lib.resolve("nowellpack.jar");
        if (!Files.isRegularFile(jar) || !Files.isRegularFile(lib.resolve("blangSDK-2.4.1.jar")))
            throw new VariantScoreAnalysis.Unavailable("Build the original Sitka installDist and supply its lib directory. See sitka.md");
        try (var z=new ZipFile(jar.toFile())) {
            var entry=z.getEntry("corrupt/NoisyBinaryModel.bl");
            if (entry==null) throw new IOException("Missing noisy binary model. Build Sitka at "+REVISION);
            String model;
            try (var in=z.getInputStream(entry)) {
                model=new String(in.readAllBytes(),StandardCharsets.UTF_8).replace("\r\n","\n");
            }
            try {
                String hash=HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(
                        model.getBytes(StandardCharsets.UTF_8)));
                if (!hash.equals(MODEL)) throw new IOException("Unexpected model source. Build Sitka at "+REVISION);
            } catch(java.security.NoSuchAlgorithmException e) { throw new IOException(e); }
        }
        Map<String,String> libraries=new TreeMap<>();
        try (var files=Files.newDirectoryStream(lib,"*.jar")) {
            for (var f:files) libraries.put(f.getFileName().toString(),FollowupSupport.hash(f));
        }
        m.put("library_sha256",libraries);
        m.put("java_sha256",FollowupSupport.hash(java));
        m.put("model_source_sha256",MODEL);
    }

    private record Runtime(Path java,Path lib,int heap,int seconds,Path dir) {
        Path stage(String name,String cls,String output,List<String> args) throws Exception {
            Path folder=Files.createDirectory(dir.resolve(name)), log=dir.resolve(name+".log");
            List<String> cmd=new ArrayList<>(List.of(java.toString(),"-Dfile.encoding=UTF-8","-Djava.awt.headless=true",
                    "-Xmx"+heap+"m","-cp",lib.toString()+File.separator+"*","corrupt."+cls));
            cmd.addAll(args);
            cmd.addAll(List.of("--experimentConfigs.managedExecutionFolder","false",
                    "--experimentConfigs.saveStandardStreams","false","--experimentConfigs.resultsHTMLPage","false",
                    "--experimentConfigs.recordExecutionInfo","false"));
            int code=AnalysisFileSupport.process(cmd,log,folder,seconds);
            Path file=folder.resolve(output);
            if (code!=0 || !Files.isRegularFile(file) || Files.size(file)==0) {
                String why=diagnostic(log);
                if (why.contains("NoClassDefFoundError") || why.contains("ClassNotFoundException")
                        || why.contains("UnsupportedClassVersionError"))
                    throw new VariantScoreAnalysis.Unavailable("Check Java 8 and the complete Sitka installDist. "+why);
                throw new IOException("Sitka "+name+" failed (exit "+code+"). "+why);
            }
            return file;
        }
    }

    private static void infer(Path source,Path dir,Map<String,String> opt,Map<String,Object> m,
                              List<String> warnings) throws Exception {
        String profile=FollowupSupport.required(opt,"profile");
        if (!Set.of("study","tutorial").contains(profile)) throw new IOException("Choose study or tutorial");
        boolean tutorial=profile.equals("tutorial");
        Path java=Path.of(FollowupSupport.required(opt,"java")).toAbsolutePath().normalize();
        Path lib=Path.of(FollowupSupport.required(opt,"lib")).toAbsolutePath().normalize();
        checkRuntime(java,lib,m);
        int seconds=FollowupSupport.integer(opt,"timeout-seconds",86400,1,604800);
        int heap=FollowupSupport.integer(opt,"heap-mb",1400,256,1000000);
        int scans=FollowupSupport.integer(opt,"scans",tutorial?10000:1000,10,10000000);
        int chains=FollowupSupport.integer(opt,"chains",tutorial?10:8,2,1000);
        int seed=FollowupSupport.integer(opt,"seed",1,0,Integer.MAX_VALUE);
        Runtime runtime=new Runtime(java,lib,heap,seconds,dir);
        Path input=source;
        Shape shape=matrix(input,true);
        m.put("input_loci",shape.loci().size());
        if (tutorial) {
            Path corrected=runtime.stage("jitter","pre.StraightenJitter","output.csv",
                    List.of("--input",source.toString(),"--neighborhoodSize","2"));
            input=runtime.stage("filter","pre.Filter","filtered.csv",
                    List.of("--input",corrected.toString(),"--lowerFraction","0.05"));
            Shape after=matrix(input,true);
            if (!after.cells().equals(shape.cells()) || !shape.loci().containsAll(after.loci()))
                throw new IOException("Unexpected IDs after filtering");
            shape=after;
            warnings.add("Tutorial preprocessing changes the input. Use study for the released binary matrices.");
        }
        List<String> args=new ArrayList<>(List.of("--model.binaryMatrix",input.toString(),"--engine.nThreads","Single"));
        if (tutorial) args.addAll(List.of("--model.globalParameterization","true","--model.fprBound","0.1",
                "--model.fnrBound","0.5","--engine","PT","--engine.initialization","FORWARD",
                "--engine.nPassesPerScan","1"));
        if (tutorial || opt.containsKey("scans")) args.addAll(List.of("--engine.nScans",Integer.toString(scans)));
        if (tutorial || opt.containsKey("chains")) args.addAll(List.of("--engine.nChains",Integer.toString(chains)));
        if (opt.containsKey("seed")) {
            args.addAll(List.of("--engine.random",Integer.toString(seed)));
            if (!tutorial) args.addAll(List.of("--engine.scmInit.random",Integer.toString(seed)));
        }
        Path posterior=runtime.stage("fit","NoisyBinaryModel","samples/phylo.csv",args);
        Path average=runtime.stage("average","post.AverageCLMatrices","average.csv",
                List.of("--csvFile",posterior.toString(),"--logisticTransform","false"));
        if (!shape.equals(matrix(average,false))) throw new IOException("Posterior IDs differ from input IDs");
        Path raw=runtime.stage("estimate","Greedy","tree.newick",
                List.of("--tipInclusionProbabilities","ReadOnlyCLMatrix",average.toString()));
        processTree(shape,raw,dir,m,warnings);
        m.put("profile",profile);
        m.put("scans",scans);
        m.put("chains",chains);
        m.put("seed",seed);
        m.put("posterior_sha256",FollowupSupport.hash(posterior));
        warnings.add("Inspect fit.log, fit/monitoring and posterior stability. A single fitted tree does not establish a unique history.");
        if (scans<(tutorial?10000:1000)) warnings.add("Reduced scan count. Use for diagnostics and assess mixing separately.");
    }
}
