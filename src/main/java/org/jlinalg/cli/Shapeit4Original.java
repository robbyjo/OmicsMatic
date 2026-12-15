/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.variant.variantcontext.Genotype;
import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.vcf.VCFFileReader;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Release-aware local SHAPEIT4 phasing and independent genotype/output checks. */
final class Shapeit4Original {
    private Shapeit4Original() {}
    static final Set<String> OPTIONS=Set.of("input","region","expected-version","executable","executable-sha256",
            "reference","scaffold","map","seed","threads","sequencing","use-ps","mcmc-iterations","timeout","bcftools","out");
    static final Map<String,String> BUILDS=Map.of(
            "a8b1d86009908fee2ac77b9bed2f888775f15c42ccfdd7b5de9e560ad2abd18f","4.1.2",
            "e2a579795067165c05672af4efb8544f88b831ff703454005956c87f0f33e068","4.1.3",
            "6ac584376e716f616ab36e48ae2de4e9f582af84dc153574e7c36e28cb5b5aff","4.2.2");
    private static final Pattern BANNER=Pattern.compile("(?m)^\\s*\\*\\s*Version\\s*:\\s*(\\d+\\.\\d+\\.\\d+)\\s*$");

    static void run(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings) throws Exception {
        String expected=FollowupSupport.required(opts,"expected-version");
        if(!Set.of("4.1.2","4.1.3","4.1.x","4.2.2").contains(expected)) throw new IOException("Choose release 4.1.2, 4.1.3, 4.2.2 or an explicitly caller-pinned ambiguous 4.1.x build");
        String exe=opts.get("executable");
        if(exe==null || exe.isBlank()) throw new VariantScoreAnalysis.Unavailable("Provide the path to an installed SHAPEIT4 executable with --executable");
        Path binary=Path.of(exe).toAbsolutePath().normalize();
        var region=Impute5Original.Region.parse(FollowupSupport.required(opts,"region"));
        int timeout=FollowupSupport.integer(opts,"timeout",3600,1,604800);
        Path scratch=Files.createDirectory(out.resolve("original-work"));
        Map<String,Impute5Original.Pin> pins=new LinkedHashMap<>();
        Path target=file(opts,"input");
        try {
            pins.put("executable",Impute5Original.Pin.read(binary));
            Path probe=scratch.resolve("banner.log");
            Impute5Original.process(List.of(binary.toString()),probe,scratch,Math.min(30,timeout));
            verifyRelease(expected,pins.get("executable").sha256(),Files.readString(probe),opts.get("executable-sha256"),manifest,warnings);
            var command=new ArrayList<>(List.of(binary.toString(),"--input",target.toString(),"--region",region.text()));
            registerVcf(pins,"input",target);
            for(String role:List.of("reference","scaffold","map")) {
                if(!opts.containsKey(role)) continue;
                Path data=file(opts,role);
                if(role.equals("map")) pins.put(role,Impute5Original.Pin.read(data)); else registerVcf(pins,role,data);
                command.addAll(List.of("--"+role,data.toString()));
            }
            int threads=FollowupSupport.integer(opts,"threads",1,1,1024);
            if(opts.containsKey("threads")) command.addAll(List.of("--thread",Integer.toString(threads)));
            if(opts.containsKey("seed")) command.addAll(List.of("--seed",Integer.toString(FollowupSupport.integer(opts,"seed",15052011,0,Integer.MAX_VALUE))));
            if(threads>1) warnings.add("Upstream multithreading can change sampled phase between runs with the same seed.");
            if(FollowupSupport.bool(opts,"sequencing",false)) command.add("--sequencing");
            if(opts.containsKey("mcmc-iterations")) {
                String scheme=opts.get("mcmc-iterations");
                if(!scheme.matches("[1-9][0-9]*[bpm](,[1-9][0-9]*[bpm])*") || !scheme.endsWith("m"))
                    throw new IOException("Use a SHAPEIT4 MCMC scheme such as 5b,1p,1b,1p,1b,1p,5m");
                command.addAll(List.of("--mcmc-iterations",scheme));
            }
            if(opts.containsKey("use-ps")) {
                double error=FollowupSupport.number(opts,"use-ps",0);
                if(!(error>0 && error<0.5)) throw new IOException("Use a positive PS error probability below 0.5");
                command.addAll(List.of("--use-PS",Double.toString(error)));
            }
            String bcftools=FollowupSupport.executable(opts.getOrDefault("bcftools","bcftools"));
            Path product=out.resolve("phased.vcf.gz"),log=out.resolve("original.log");
            command.addAll(List.of("--output",product.toAbsolutePath().toString()));
            try(var main=open(pins,"input",region,bcftools,scratch,timeout);
                var reference=open(pins,"reference",region,bcftools,scratch,timeout);
                var scaffold=open(pins,"scaffold",region,bcftools,scratch,timeout)) {
                if(main.reader().getFileHeader().getNGenotypeSamples()==0) throw new IOException("Target must contain samples with diploid genotypes");
                if(opts.containsKey("use-ps") && !main.reader().getFileHeader().hasFormatLine("PS")) throw new IOException("The chosen --use-ps mode requires an input FORMAT/PS declaration");
                List<String> names=main.reader().getFileHeader().getGenotypeSamples();
                if(reference!=null && !Collections.disjoint(names,reference.reader().getFileHeader().getGenotypeSamples()))
                    throw new IOException("Target and reference have overlapping sample IDs; separate chromosomes from the same individual before phasing");
                if(scaffold!=null && Collections.disjoint(names,scaffold.reader().getFileHeader().getGenotypeSamples()))
                    throw new IOException("Scaffold sample IDs have no overlap with the target");
                int exit=Impute5Original.process(command,log,scratch,timeout);
                if(exit!=0 || !Files.isRegularFile(product)) throw new IOException("Original SHAPEIT4 returned "+exit+" or omitted the phased VCF. Check the indexed inputs, sample and region overlap: "+Impute5Original.diagnostic(log));
                try(var phased=new VCFFileReader(product,false);var records=phased.iterator()) {
                    if(!names.equals(phased.getFileHeader().getGenotypeSamples())) throw new IOException("Phased VCF changed the input sample IDs or order");
                    audit(main,reference,scaffold,names,region,records,manifest,warnings);
                }
                manifest.put("samples",names.size());
            }
            List<String> messages;
            try(var lines=Files.lines(log)) {
                messages=lines.map(s->s.replaceAll("\u001B\\[[0-9;]*m","").strip()).filter(s->s.toLowerCase(Locale.ROOT).contains("warning")).distinct().limit(12).toList();
            }
            warnings.addAll(messages);
            for(var entry:pins.entrySet()) { entry.getValue().check();manifest.put(entry.getKey()+"_sha256",entry.getValue().sha256()); }
            manifest.put("phased_vcf_sha256",FollowupSupport.hash(product));
        } finally { FollowupSupport.removeTree(scratch); }
    }

    private static Path file(Map<String,String> options,String name) {
        return Path.of(FollowupSupport.required(options,name)).toAbsolutePath().normalize();
    }
    private static void registerVcf(Map<String,Impute5Original.Pin> pins,String key,Path data) throws IOException {
        pins.put(key,Impute5Original.Pin.read(data));
        pins.put(key+"_index",Impute5Original.Pin.read(Impute5Original.index(data)));
    }
    private static Impute5Original.Selection open(Map<String,Impute5Original.Pin> pins,String key,Impute5Original.Region region,
                                                  String bcftools,Path scratch,int timeout) throws Exception {
        if(!pins.containsKey(key)) return null;
        return Impute5Original.selection(pins.get(key).path(),pins.get(key+"_index").path(),region,bcftools,scratch,key,timeout,true);
    }
    static void verifyRelease(String expected,String sha,String text,String callerPin,Map<String,Object> manifest,List<String> warnings) throws IOException {
        if(callerPin!=null && (!callerPin.matches("(?i)[0-9a-f]{64}") || !sha.equalsIgnoreCase(callerPin)))
            throw new IOException("Executable SHA-256 differs from --executable-sha256. Restore the intended binary.");
        var matcher=BANNER.matcher(text);
        if(!text.contains("SHAPEIT") || !matcher.find()) throw new VariantScoreAnalysis.Unavailable("Cannot establish a SHAPEIT4 runtime. Check the executable and shared libraries");
        String banner=matcher.group(1), known=BUILDS.get(sha);
        manifest.put("runtime_banner",banner);
        if(known!=null) {
            String correctBanner=known.equals("4.1.3")?"4.1.2":known;
            if(!correctBanner.equals(banner) || !(expected.equals(known) || expected.equals("4.1.x") && known.startsWith("4.1.")))
                throw new VariantScoreAnalysis.Unavailable("Verified release "+known+" does not match the requested version or expected banner");
            manifest.put("runtime_release",known);manifest.put("identity_evidence","checksum of verified upstream source build");
        } else if(expected.equals("4.2.2") && banner.equals(expected)) {
            manifest.put("runtime_release",expected);manifest.put("identity_evidence","executable version banner");
        } else if(expected.equals("4.1.x") && banner.equals("4.1.2") && callerPin!=null) {
            manifest.put("identity_evidence","caller-pinned digest; ambiguous 4.1.2/4.1.3 banner");
            warnings.add("Upstream 4.1.2 and 4.1.3 print the same banner. The caller's digest identifies the file; its exact source release is unresolved.");
        } else throw new VariantScoreAnalysis.Unavailable("Release cannot be established from this executable. Use a verified release build, or --expected-version 4.1.x and --executable-sha256 for an explicitly unresolved 4.1.x release");
    }

    /** Match the output to biallelic target rows, restricting to exact shared alleles when a reference is supplied. */
    private static void audit(Impute5Original.Selection target,Impute5Original.Selection reference,Impute5Original.Selection scaffold,
                              List<String> samples,Impute5Original.Region region,Iterator<VariantContext> out,
                              Map<String,Object> manifest,List<String> warnings) throws IOException {
        Sites ref=new Sites(reference),scaf=new Sites(scaffold);
        long n=0,skipped=0,called=0,missing=0,phasedHets=0,anchors=0;
        int[] strand=new int[samples.size()];Arrays.fill(strand,-1);
        while(target.records().hasNext()) {
            var in=target.records().next();
            if(!region.contains(in.getContig(),in.getStart()) || !in.isBiallelic()) {skipped++;continue;}
            if(reference!=null && ref.match(in)==null) {skipped++;continue;}
            if(!out.hasNext()) throw new IOException("Phased output ended before an eligible target site");
            var row=out.next();
            if(!in.getContig().equals(row.getContig()) || in.getStart()!=row.getStart() || !in.getAlleles().equals(row.getAlleles()))
                throw new IOException("Output variant differs from eligible input at "+in.getContig()+":"+in.getStart());
            var guide=scaf.match(in);n++;
            for(int i=0;i<samples.size();i++) {
                String id=samples.get(i);Genotype src=in.getGenotype(id),fit=row.getGenotype(id);
                if(src==null || src.getPloidy()!=2) throw new IOException("Use diploid target GT in the selected region");
                if(fit==null || !fit.isCalled() || fit.getPloidy()!=2 || !fit.isPhased()) throw new IOException("Output must contain complete phased diploid GT");
                if(fit.isHet()) phasedHets++;
                if(!src.isCalled() || src.isMixed()) {missing++;continue;}
                if(src.countAllele(in.getAlternateAllele(0))!=fit.countAllele(row.getAlternateAllele(0)))
                    throw new IOException("Phasing changed a fully called input genotype at "+row.getContig()+":"+row.getStart());
                called++;
                Genotype anchor=guide==null?null:guide.getGenotype(id);
                if(anchor!=null && anchor.isPhased() && anchor.isHet() && src.isHet() && !anchor.isMixed()) {
                    int orientation=anchor.getAllele(0).equals(fit.getAllele(0))?0:1;
                    if(strand[i]>=0 && strand[i]!=orientation) throw new IOException("Output violates relative phase at a shared scaffold heterozygote");
                    strand[i]=orientation;anchors++;
                }
            }
        }
        if(n==0 || out.hasNext()) throw new IOException("Output is empty or includes variant rows absent from the input intersection");
        if(scaffold!=null && anchors==0) warnings.add("No phased scaffold heterozygotes could be verified on the selected target genotypes.");
        manifest.put("phased_sites",n);manifest.put("omitted_target_records",skipped);
        manifest.put("preserved_complete_calls",called);manifest.put("originally_missing_or_partial_calls",missing);
        manifest.put("output_phased_heterozygotes",phasedHets);manifest.put("verified_scaffold_heterozygotes",anchors);
    }
    private static final class Sites {
        private final Iterator<VariantContext> iter;
        private VariantContext next;
        private int position=-1;
        private final Map<List<htsjdk.variant.variantcontext.Allele>,VariantContext> atPosition=new HashMap<>();
        Sites(Impute5Original.Selection data) {
            iter=data==null?Collections.emptyIterator():data.records();
            next=iter.hasNext()?iter.next():null;
        }
        VariantContext match(VariantContext target) {
            int pos=target.getStart();
            if(pos!=position) {
                atPosition.clear();position=pos;
                while(next!=null && next.getStart()<=pos) {
                    if(next.getStart()==pos && next.isBiallelic()) atPosition.put(next.getAlleles(),next);
                    next=iter.hasNext()?iter.next():null;
                }
            }
            return atPosition.get(target.getAlleles());
        }
    }
}
