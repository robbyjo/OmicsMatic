/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.FollowupSupport.*;

/** Phased segment detection, explicit endpoint refinement and reported-cM filtering. */
final class IbdWorkflowCli {
    private IbdWorkflowCli() {}
    static final String HAP="846ddf08db5590339c58072fa9944fff8466f9c2825f9c02612cb9d38492752c";
    static final String ENDS="b491ffe34768f844175a158f70a5efbd8720d29d9c29de4386a66283c18709fc";
    private static final Set<String> DETECT=Set.of("min-seed","min-extend","min-output","min-mac","min-markers","max-gap");
    private static final Set<String> REFINE=Set.of("err","gc-err","gc-bp","estimate-err","min-maf","nsamples","quantiles","seed","ne");
    private static final String INSTALL="Install the pinned JARs with python tools/literature/install_ibd_tools.py --home DIR and supply --home DIR. See docs/ibd-tools.md.";
    private static final String HELP="""
        ibd-tools --method detect --vcf PHASED.vcf.gz --map GENETIC.map --home DIR --out NEW
          [--profile default|ancient-comparison|families-1|families-1-2|families-1-3|families-1-4|families-1-5|ukbb|population-3cm]
          [--min-seed CM --min-extend CM --min-output CM --max-gap BP --min-markers N --min-mac N]
          [--min-maf FRACTION --min-reported-cm CM]
        ibd-tools --method refine --vcf PHASED.vcf.gz --map GENETIC.map --segments INPUT.ibd.gz --out NEW
          --home DIR [--chrom CHR --profile default|ukbb|topmed|simulation-50k]
          [--err P --estimate-err true|false --gc-err P --gc-bp BP --min-maf P --ne N
           --quantiles 0.5,0.95 --nsamples N --seed N]
        Both upstream methods support --exclude-samples FILE --threads N --heap-mb MB --timeout SECONDS.
        ibd-tools --method filter --segments INPUT.ibd.gz --min-reported-cm CM --out NEW
        Native filtering uses the reported length column. See docs/ibd-tools.md for profiles and warnings.
        """;
    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {out.print(HELP);return 0;}
        try {
            var allowed=new HashSet<>(Set.of("method","out","profile","vcf","map","segments","home","chrom","exclude-samples",
                    "threads","heap-mb","timeout","min-reported-cm"));
            allowed.addAll(DETECT);allowed.addAll(REFINE);
            var o=options(args,allowed);
            String method=required(o,"method");
            if (!Set.of("detect","refine","filter").contains(method)) throw new IOException("Choose detect, refine or filter");
            int[] status={0};
            externalTransaction(o,"ibd-tools",(dir,manifest)->{
                Path work=Files.createDirectory(dir.resolve("work"));
                List<String> warnings=new ArrayList<>();
                try {
                    if (method.equals("filter")) {
                        if (!Set.of("method","out","segments","min-reported-cm").containsAll(o.keySet())) throw new IOException("filter accepts only --segments and --min-reported-cm");
                        required(o,"min-reported-cm");
                        Path input=input(o,"segments");
                        var hashes=Map.of(input,hash(input));
                        var counts=IbdSegments.scan(input,null,null,null,false,minimum(o),work.resolve("filtered.ibd.gz"));
                        manifest.put("input_sha256",Map.of("segments",hashes.get(input)));
                        reportFilter(manifest,warnings,counts);
                        RegenieRuntime.verify(hashes);
                    } else {
                        upstream(method,o,dir,work,manifest,warnings);
                    }
                    manifest.put("analysis_status",warnings.isEmpty()?"completed":"completed-with-warnings");
                    if (!warnings.isEmpty()) {
                        Files.write(dir.resolve("WARNINGS.md"),warnings);
                        err.println("IBD WARNING. "+String.join(" ",warnings));
                    }
                    Files.move(work,dir.resolve("results"));
                } catch(Exception ex) {
                    Path log=work.resolve("segments.log");
                    if(Files.isRegularFile(log)) Files.move(log,dir.resolve("upstream.log"));
                    for(String partial:List.of("segments.ibd.gz","segments.hbd.gz","filtered.ibd.gz")) Files.deleteIfExists(work.resolve(partial));
                    Files.deleteIfExists(work);
                    status[0]=ex instanceof Unavailable?3:2;
                    String label=status[0]==3?"SKIPPED ANALYSIS":"IBD FAILED";
                    String msg=label+". "+ex.getMessage()+" Inspect the inputs and logs, then retry in a new output directory.";
                    manifest.put("analysis_status",status[0]==3?"skipped-dependency-unavailable":"failed");
                    Files.writeString(dir.resolve("WARNINGS.md"),msg+"\n");err.println(msg);
                }
            });
            return status[0];
        } catch(Exception ex) {err.println("IBD FAILED. "+ex.getMessage());return 2;}
    }
    private static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String msg){super(msg);}
    }
    private static Path input(Map<String,String> o,String key) throws IOException {
        return Path.of(required(o,key)).toRealPath();
    }
    private static double minimum(Map<String,String> o) {
        double cm=number(o,"min-reported-cm",0);
        if (cm<0) throw new IllegalArgumentException("Reported-cM minimum must be nonnegative");
        return cm;
    }
    private static void reportFilter(Map<String,Object> manifest,List<String> warnings,IbdSegments.Count c) {
        manifest.put("before_length_filter",c.rows());manifest.put("after_length_filter",c.retained());
        if(c.retained()==0) warnings.add("No segments meet the reported-cM filter. Check the input, length units and cutoff before downstream analysis.");
    }
    private static Map<String,String> settings(String profile,boolean detect) {
        var p=new LinkedHashMap<String,String>();
        if (profile.equals("default")) return p;
        if (!detect) {
            switch(profile) {
                case "ukbb" -> p.put("err","0.0003");
                case "topmed" -> p.put("err","0.00015");
                case "simulation-50k" -> p.put("ne","50000");
                default -> throw new IllegalArgumentException("Unknown refinement profile "+profile);
            }
            return p;
        }
        switch(profile) {
            case "ancient-comparison" -> p.putAll(Map.of("min-seed","0.1","min-extend","0.05","max-gap","500000"));
            case "ukbb" -> p.putAll(Map.of("min-seed","1.8","min-extend","0.5","min-output","1.8","min-maf","0.001"));
            case "population-3cm" -> p.put("min-reported-cm","3");
            case "families-1" -> family(p,"1","0.5","80");
            case "families-1-2" -> family(p,"0.5","0.3","60");
            case "families-1-3","families-1-4" -> family(p,"0.3","0.15","45");
            case "families-1-5" -> family(p,"0.05","0.02","20");
            default -> throw new IllegalArgumentException("Unknown detection profile "+profile);
        }
        return p;
    }
    private static void family(Map<String,String> p,String seed,String extend,String markers) {
        p.putAll(Map.of("min-seed",seed,"min-extend",extend,"min-output",seed,"min-mac","6","min-markers",markers));
    }
    private static void upstream(String method,Map<String,String> o,Path dir,Path work,Map<String,Object> manifest,List<String> warnings) throws Exception {
        boolean detect=method.equals("detect");
        var allowed=new HashSet<>(detect?DETECT:REFINE);
        allowed.addAll(Set.of("min-maf","profile","method","out","vcf","map","home","threads","timeout","heap-mb","exclude-samples"));
        if (detect) allowed.add("min-reported-cm"); else allowed.addAll(Set.of("segments","chrom"));
        if(!allowed.containsAll(o.keySet())) throw new IOException("An option does not apply to "+method+". See ibd-tools --help.");
        String name=detect?"hap-ibd":"ibd-ends";
        String home=o.getOrDefault("home",System.getenv("OMICSMATIC_IBD_HOME"));
        if(home==null || home.isBlank()) throw new Unavailable(INSTALL);
        Path jar=Path.of(home).resolve(name+".jar").toAbsolutePath().normalize();
        if(!Files.isRegularFile(jar) || !hash(jar).equals(detect?HAP:ENDS)) throw new Unavailable("Unavailable or unqualified "+name+" JAR. "+INSTALL);
        var files=new LinkedHashMap<String,Path>();
        for(String k:List.of("vcf","map")) files.put(k,input(o,k));
        if(!detect) files.put("segments",input(o,"segments"));
        if(o.containsKey("exclude-samples")) files.put("exclude-samples",input(o,"exclude-samples"));
        var hashes=new LinkedHashMap<Path,String>();
        var pins=new LinkedHashMap<String,String>();
        for(var e:files.entrySet()) {String h=hash(e.getValue());hashes.put(e.getValue(),h);pins.put(e.getKey(),h);}
        hashes.put(jar,detect?HAP:ENDS);
        manifest.put("input_sha256",pins);manifest.put("runtime_sha256",hashes.get(jar));
        String profile=o.getOrDefault("profile","default");
        var cfg=settings(profile,detect);
        if(profile.equals("ancient-comparison"))
            warnings.add("The ancient-DNA comparison assumes the study's SNP quality filtering before detection. The authors reported fragmented calls and low power on imputed ancient DNA.");
        for(String k:allowed) if(o.containsKey(k) && (DETECT.contains(k)||REFINE.contains(k)||k.equals("min-reported-cm"))) cfg.put(k,o.get(k));
        var cohort=IbdSegments.cohort(files.get("vcf"),files.get("exclude-samples"),detect && cfg.containsKey("min-maf"));
        manifest.put("analyzed_samples",cohort.samples().size());manifest.put("profile",profile);
        String chrom=o.getOrDefault("chrom",cohort.firstChrom());
        if (!detect) cfg.put("chrom",chrom);
        if (detect && cfg.containsKey("min-maf")) {
            String maf=cfg.remove("min-maf");
            int mac=IbdSegments.mac(maf,cohort.samples().size());
            cfg.put("min-mac",Integer.toString(Math.max(mac,integer(cfg,"min-mac",2,1,Integer.MAX_VALUE))));
            manifest.put("minimum_frequency",maf);manifest.put("frequency_to_mac",mac);
        }
        boolean filter=cfg.containsKey("min-reported-cm");
        double cm=minimum(cfg);cfg.remove("min-reported-cm");
        cfg.put("nthreads",Integer.toString(integer(o,"threads",1,1,Integer.MAX_VALUE)));
        String java=Path.of(System.getProperty("java.home"),"bin",File.separatorChar=='\\'?"java.exe":"java").toString();
        var cmd=new ArrayList<>(List.of(java,
                "-Xmx"+integer(o,"heap-mb",1024,64,Integer.MAX_VALUE)+"m","-jar",jar.toString(),"gt="+files.get("vcf"),
                "map="+files.get("map"),"out="+work.resolve("segments").toAbsolutePath()));
        if(files.containsKey("exclude-samples")) cmd.add("excludesamples="+files.get("exclude-samples"));
        IbdSegments.Count inputSegments=null;
        if(!detect) {
            cmd.add("ibd="+files.get("segments"));
            inputSegments=IbdSegments.scan(files.get("segments"),cohort,chrom,null,false,0,null);
            manifest.put("input_segments",inputSegments.rows());manifest.put("segments_on_selected_chromosome_with_included_samples",inputSegments.eligible());
        }
        cfg.forEach((k,v)->cmd.add(k+"="+v));
        manifest.put("upstream_parameters",new TreeMap<>(cfg));
        process(cmd,dir,integer(o,"timeout",14400,1,Integer.MAX_VALUE));
        Path ibd=work.resolve("segments.ibd.gz");
        String log=Files.readString(work.resolve("segments.log"));
        long loggedSamples=count(log,"samples");
        if(loggedSamples!=cohort.samples().size()) throw new IOException("Upstream sample count differs from the VCF sample set");
        if(detect) {
            var segments=IbdSegments.scan(ibd,cohort,null,false,true,cm,filter?work.resolve("filtered.ibd.gz"):null);
            var hbd=IbdSegments.scan(work.resolve("segments.hbd.gz"),cohort,null,true,true,0,null);
            if(segments.rows()!=count(log,"IBD segments") || hbd.rows()!=count(log,"HBD segments")) throw new IOException("Segment files disagree with the upstream summary");
            manifest.put("ibd_segments",segments.rows());manifest.put("hbd_segments",hbd.rows());
            if (segments.rows()==0) warnings.add("No between-individual segments detected. Review phasing, genetic map, sample set and thresholds.");
            if (filter) {manifest.put("minimum_reported_cm",cm);reportFilter(manifest,warnings,segments);}
        } else {
            long n=IbdSegments.endpoints(ibd,cohort,chrom,cfg.getOrDefault("quantiles","0.5").split(",",-1).length,
                    integer(cfg,"nsamples",0,0,Integer.MAX_VALUE));
            if(n!=count(log,"segments") || n>inputSegments.eligible()) throw new IOException("Refined segment count differs from the upstream summary or eligible input");
            manifest.put("refined_segments",n);
            if(n==0 || n!=inputSegments.rows()) warnings.add("Refined "+n+" of "+inputSegments.rows()+" input rows. Check the selected chromosome, sample IDs and overlap with mapped markers.");
        }
        for(String line:log.lines().toList())
            if(line.contains("Recommendation:") || line.toLowerCase(Locale.ROOT).contains("warning:")) warnings.add(line.trim());
        RegenieRuntime.verify(hashes);
    }
    private static long count(String log,String label) throws IOException {
        var m=Pattern.compile("(?m)^\\s*"+Pattern.quote(label)+"\\s*:\\s*([0-9,]+)\\s*$").matcher(log);
        if(!m.find()) throw new IOException("Missing upstream summary count for "+label);
        return Long.parseLong(m.group(1).replace(",",""));
    }
}
