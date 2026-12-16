/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Runs the Broad Haploview release in its own JVM on local genotypes. */
final class HaploviewOriginal {
    private HaploviewOriginal() {}
    static final String JAR_SHA = "2afe8c20d15c4a9543657b0d414ab3f431a7d88bf04ecc17286f2c8dd7985dda";
    private static final String MAIN = "edu.mit.wi.haploview.HaploView";
    private static final String INSTALL = "Install Broad Haploview 4.2 with tools/literature/haploview_original_setup.py and supply --jar";
    private static final Map<String,String> BLOCKS = Map.of("gabriel","GAB","four-gamete","GAM","spine","SPI","all","ALL");
    private static final Set<String> OPTIONS = Set.of("runtime-version","jar","java","ped","haplotypes","info","out",
            "map","color","values","max-distance-kb","min-maf","min-genotyped","hwe-min-p","max-mendel",
            "max-missing-person","skip-checks","blocks","block-maf","strong-low-ci","strong-high-ci",
            "recombination-high-ci","memory-mb","timeout-seconds");
    static final String HELP = """
        haploview call-original --runtime-version 4.2 --jar Haploview.jar --out NEW_DIRECTORY
          (--ped DATA.ped | --haplotypes DATA.haps) --info MARKERS.info [--java /path/to/java]
          [--map svg|png|both|none] [--color standard|rsq] [--values dprime|rsq|none]
          [--max-distance-kb N] [--min-maf F] [--min-genotyped F] [--hwe-min-p P]
          [--max-mendel N] [--max-missing-person F] [--skip-checks true|false]
          [--blocks gabriel|four-gamete|spine|all] [--block-maf F] [--strong-low-ci F]
          [--strong-high-ci F] [--recombination-high-ci F] [--memory-mb N] [--timeout-seconds N]
        Provide a single-chromosome, position-ordered marker INFO file. PED uses six pedigree fields and two alleles per marker.
        Haploview HAPS uses two chromosome rows per individual, each with family, individual and marker alleles.
        The original table and marker checks are result.LD and result.CHECK. Default map output is result.LD.SVG.
        PNG/BOTH require an older JVM compatible with the original Jimi encoder; Temurin 8u345 is verified.
        Color and printed values are independent. To show r-squared labels and gray cells use --values rsq --color rsq.
        Read WARNINGS.md for missing dependencies or zero informative pairs (exit 3), and malformed inputs/caller errors (exit 2).
        """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);return 0;
        }
        try {
            var opts=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("Haploview","call-original",opts,out,err,
                    (work,manifest,warnings)->analyze(opts,work,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See haploview call-original --help.");return 2;
        }
    }

    private static Path readable(String path) throws IOException {
        Path p=Path.of(path).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)||!Files.isReadable(p))
            throw new VariantScoreAnalysis.Unavailable("Restore readable file "+p);
        return p;
    }
    private static String pick(Map<String,String> o,String key,String fallback,Map<String,String> choices) {
        String value=o.getOrDefault(key,fallback);
        if (!choices.containsKey(value)) throw new IllegalArgumentException("Choose --"+key+" from "+choices.keySet());
        return choices.get(value);
    }
    private static void threshold(Map<String,String> opts, List<String> flags,String key,String flag,double max) {
        if (!opts.containsKey(key)) return;
        double number=FollowupSupport.number(opts,key,0);
        if (number<0||number>max) throw new IllegalArgumentException("--"+key+" must be in [0,"+max+"]");
        flags.addAll(List.of(flag,opts.get(key)));
    }

    static List<String> settings(Map<String,String> o) {
        List<String> flags=new ArrayList<>(List.of("-dprime","-check"));
        String map=o.getOrDefault("map","svg");
        if (!Set.of("svg","png","both","none").contains(map)) throw new IllegalArgumentException("--map accepts svg, png, both or none");
        if (map.equals("png")||map.equals("both")) flags.add("-png");
        if (map.equals("svg")||map.equals("both")) flags.add("-svg");
        flags.addAll(List.of("-ldcolorscheme",pick(o,"color","standard",Map.of("standard","DEFAULT","rsq","RSQ")),
                "-ldvalues",pick(o,"values","dprime",Map.of("dprime","DPRIME","rsq","RSQ","none","NONE"))));
        boolean skip=FollowupSupport.bool(o,"skip-checks",false);
        if (skip && List.of("min-maf","min-genotyped","hwe-min-p","max-mendel").stream().anyMatch(o::containsKey))
            throw new IllegalArgumentException("Original -skipcheck bypasses marker QC. Remove --skip-checks to apply the selected marker thresholds");
        if (skip) flags.add("-skipcheck");
        if (o.containsKey("max-distance-kb")) flags.addAll(List.of("-maxdistance",
                Integer.toString(FollowupSupport.integer(o,"max-distance-kb",500,0,Integer.MAX_VALUE/1000))));
        if (o.containsKey("max-mendel")) flags.addAll(List.of("-maxMendel",
                Integer.toString(FollowupSupport.integer(o,"max-mendel",1,0,Integer.MAX_VALUE))));
        threshold(o,flags,"min-maf","-minMAF",0.5);
        threshold(o,flags,"min-genotyped","-minGeno",1);
        threshold(o,flags,"hwe-min-p","-hwcutoff",1);
        threshold(o,flags,"max-missing-person","-missingCutoff",1);
        if (o.containsKey("blocks")) flags.addAll(List.of("-blockoutput",pick(o,"blocks","gabriel",BLOCKS)));
        if (List.of("block-maf","strong-low-ci","strong-high-ci","recombination-high-ci").stream().anyMatch(o::containsKey)
                && !Set.of("gabriel","all").contains(o.getOrDefault("blocks","")))
            throw new IllegalArgumentException("Gabriel block thresholds require --blocks gabriel or all");
        threshold(o,flags,"block-maf","-blockMAFThresh",0.5);
        threshold(o,flags,"strong-low-ci","-blockCutLowCI",1);
        threshold(o,flags,"strong-high-ci","-blockCutHighCI",1);
        threshold(o,flags,"recombination-high-ci","-blockRecHighCI",1);
        return flags;
    }

    private static int process(List<String> command,Path working,Path log,int timeout) throws IOException,InterruptedException {
        Process p=new ProcessBuilder(command).directory(working.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start();
        try {
            if (!p.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Haploview timed out. Inspect upstream.log or increase --timeout-seconds");
            return p.exitValue();
        } finally {if (p.isAlive()) {p.destroyForcibly();p.waitFor();}}
    }

    static void checkTable(Path path, Map<String,Object> manifest,List<String> warnings) throws IOException {
        if (!Files.isRegularFile(path)) throw new IOException("Missing original LD table. Inspect upstream.log");
        long pairs=0,finite=0;
        try (var in=Files.newBufferedReader(path)) {
            String title=in.readLine();
            if (title==null||!title.equals("L1\tL2\tD'\tLOD\tr^2\tCIlow\tCIhi\tDist\tT-int"))
                throw new IOException("Invalid original LD header. See upstream.log");
            for (String row;(row=in.readLine())!=null;) {
                String[] f=row.split("\t",-1);
                if (f.length!=9||f[0].isBlank()||f[1].isBlank()) throw new IOException("Invalid original LD record at row "+(pairs+2));
                double r2=Double.parseDouble(f[4]);
                if (Double.isFinite(r2)) {
                    if (r2<0||r2>1) throw new IOException("Original r² is outside [0,1] at row "+(pairs+2));
                    finite++;
                }
                pairs++;
            }
        }
        manifest.put("ld_pairs",pairs);manifest.put("finite_r_squared_pairs",finite);
        if (finite==0) throw new VariantScoreAnalysis.Unavailable("No finite LD pairs remained. Check marker positions, distance, allele variation, pedigree and QC thresholds");
        if (finite<pairs) warnings.add((pairs-finite)+" original pairs have undefined r². Inspect result.LD and result.CHECK before interpreting their map cells.");
    }

    private static void analyze(Map<String,String> o,Path w,Map<String,Object> m,List<String> warnings) throws Exception {
        if (!FollowupSupport.required(o,"runtime-version").equals("4.2")) throw new IOException("The qualified original is --runtime-version 4.2");
        List<String> flags=settings(o);
        if (!o.containsKey("jar")) throw new VariantScoreAnalysis.Unavailable(INSTALL);
        Path jar=readable(o.get("jar"));
        if (!FollowupSupport.hash(jar).equals(JAR_SHA)) throw new VariantScoreAnalysis.Unavailable("JAR checksum differs from the Broad 4.2 release. "+INSTALL);
        String exe=System.getProperty("os.name").startsWith("Windows")?"java.exe":"java";
        Path java=readable(o.getOrDefault("java",Path.of(System.getProperty("java.home"),"bin",exe).toString()));
        if (!Files.isExecutable(java)) throw new VariantScoreAnalysis.Unavailable("Supply the executable path to --java");
        if (o.containsKey("ped")==o.containsKey("haplotypes")) throw new IOException("Select one genotype input with --ped or --haplotypes");
        String inputKey=o.containsKey("ped")?"ped":"haplotypes";
        Path input=readable(o.get(inputKey)),info=readable(FollowupSupport.required(o,"info"));
        int heap=FollowupSupport.integer(o,"memory-mb",512,64,Integer.MAX_VALUE);
        List<String> base=List.of(java.toString(),"-Xmx"+heap+"m","-Djava.awt.headless=true","-Duser.language=en","-Duser.country=US","-cp",jar.toString(),MAIN);
        Path log=w.getParent().resolve("upstream.log"), version=w.getParent().resolve("version.log"), jre=w.getParent().resolve("java-version.log");
        var probe=new ArrayList<>(base);probe.add("-version");
        if (process(List.of(java.toString(),"-version"),w,jre,30)!=0 || process(probe,w,version,30)!=0 ||
                Files.readAllLines(version).stream().noneMatch(s->s.strip().equals("4.2")))
            throw new VariantScoreAnalysis.Unavailable("Haploview 4.2 could not start with the selected JVM. Check version.log or supply --java");
        m.put("jar_sha256",JAR_SHA);m.put("original_version","4.2");m.put("java_version",Files.readAllLines(jre));
        m.put("input_sha256",Map.of(inputKey,FollowupSupport.hash(input),"info",FollowupSupport.hash(info)));
        List<String> cmd=new ArrayList<>(base);
        cmd.addAll(List.of("-n",inputKey.equals("ped")?"-pedfile":"-haps",input.toString(),"-info",info.toString()));
        cmd.addAll(flags);cmd.addAll(List.of("-out","result"));m.put("original_command",cmd);
        int result=process(cmd,w,log,FollowupSupport.integer(o,"timeout-seconds",86400,1,Integer.MAX_VALUE));
        if (result!=0) {
            String last="";boolean jimi=false;
            try (var lines=Files.newBufferedReader(log)) {
                for (String line;(line=lines.readLine())!=null;) {
                    if (line.contains("runFinalizersOnExit")) jimi=true;
                    if (!line.isBlank()&&!line.stripLeading().startsWith("at ")) last=line.strip();
                }
            }
            if (jimi) throw new VariantScoreAnalysis.Unavailable("The selected JVM cannot run the original PNG encoder. Use --map svg or none, or --java with verified Temurin 8u345 for PNG. See upstream.log");
            throw new IOException("Haploview exited "+result+". "+last+". See upstream.log");
        }
        Path checks=w.resolve("result.CHECK");
        if (!Files.isRegularFile(checks)) throw new IOException("Missing original marker quality checks");
        long markers=0, flagged=0;
        try (var reader=Files.newBufferedReader(checks)) {
            String header=reader.readLine();
            if (header==null || !header.startsWith("#\tName\tPosition\t") || !header.contains("\tRating\t"))
                throw new IOException("Invalid original marker-check header");
            for (String line; (line=reader.readLine())!=null;) {
                String[] fields=line.split("\t",-1);
                if (fields.length<12) throw new IOException("Incomplete original marker QC record");
                markers++;
                if (fields[11].equals("BAD")) flagged++;
            }
        }
        m.put("markers_checked",markers);m.put("markers_rated_bad",flagged);
        if (flagged>0) warnings.add("Haploview rated "+flagged+" of "+markers+" markers BAD. Inspect result.CHECK and the selected QC settings.");
        checkTable(w.resolve("result.LD"),m,warnings);
        for (String ext: List.of("PNG","SVG")) if (flags.contains("-"+ext.toLowerCase(Locale.ROOT))) {
            Path img=w.resolve("result.LD."+ext);
            if (!Files.isRegularFile(img)||Files.size(img)==0) throw new IOException("Missing requested original "+ext+" map");
        }
    }
}
