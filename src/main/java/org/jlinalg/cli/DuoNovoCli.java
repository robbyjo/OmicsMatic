/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R032. Classify candidate human duo variants on harmonized phase blocks. */
final class DuoNovoCli {
    private DuoNovoCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    duonovo classify --vcf phased.vcf.gz --proband EXACT_ID --out NEW
                      [--test alt|both] [--depth 20] [--gq 30] [--width 10000] [--boundary 2000]
                      [--ibd 0] [--non-ibd 40] [--targets targets.bed] [--exclude regions.bed]
                    Use sorted, nonoverlapping diploid VCF records for exactly two samples.
                    GT, DP, GQ and PS are required. Use unphased 0/0 or 1/1 for homozygous parents.
                    Width and non-IBD cutoffs are strict. BED intervals are zero-based, end-exclusive.
                    Check candidates.tsv and summary.tsv. Research estimates require independent review.
                    SKIP3 missing files. FAIL2 invalid inputs. See docs/literature/duonovo.md.""");
            return 0;
        }
        try {
            if (!args[0].equals("classify")) throw new IOException("Choose classify");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("vcf","proband","test","depth","gq","width","boundary","ibd","non-ibd","out","targets","exclude"));
            return VariantScoreAnalysis.execute("duonovo","classify",opt,out,err,
                    (dir,m,w)->classify(opt,dir,m,w));
        } catch(Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See duonovo --help.");
            return 2;
        }
    }
    private record Settings(int depth,int gq,int width,int boundary,int ibd,int nonIbd,boolean both) {
        static Settings read(Map<String,String> o) throws IOException {
            String test=o.getOrDefault("test","alt");
            if (!Set.of("alt","both").contains(test)) throw new IOException("Choose alt or both");
            Settings s=new Settings(get(o,"depth",20),get(o,"gq",30),get(o,"width",10000),
                    get(o,"boundary",2000),get(o,"ibd",0),get(o,"non-ibd",40),test.equals("both"));
            if (s.ibd>=s.nonIbd) throw new IOException("Use --ibd below --non-ibd");
            if (2L*s.boundary>s.width) throw new IOException("Use --width at least twice --boundary");
            return s;
        }
        private static int get(Map<String,String> o,String key,int d) {
            return FollowupSupport.integer(o,key,d,0,Integer.MAX_VALUE);
        }
    }
    private static int unsigned(String v,String name) throws IOException {
        try {
            int x=Integer.parseInt(v);
            if (x>=0) return x;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected nonnegative "+name+", found "+v);
    }
    private record Region(int start,int end) {}
    private static Map<String,TreeMap<Integer,Integer>> bed(Map<String,String> o,String key,Map<String,Object> m)
            throws IOException {
        Map<String,TreeMap<Integer,Integer>> regions=new HashMap<>();
        if (!o.containsKey(key)) return regions;
        var pin=input(o,key);
        try (var r=FollowupSupport.textReader(pin.path())) {
            for (String line;(line=r.readLine())!=null;) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] f=line.split("\t",-1);
                if (f.length<3 || f[0].isBlank()) throw new IOException("Provide tab-separated BED for --"+key);
                int start=unsigned(f[1],key),end=positive(f[2],key);
                if (end<=start) throw new IOException("BED end must exceed start");
                regions.computeIfAbsent(f[0],k->new TreeMap<>()).merge(start+1,end,Math::max);
            }
        }
        if (regions.isEmpty()) throw new IOException("No intervals for --"+key);
        // Prefix maxima allow a single floor lookup, including nested BED intervals.
        for (var map:regions.values()) {
            int max=0;
            for (var e:map.entrySet()) e.setValue(max=Math.max(max,e.getValue()));
        }
        pin.check();
        m.put(key+"_sha256",pin.sha256());
        return regions;
    }
    private static boolean overlap(TreeMap<Integer,Integer> map,int start,int end) {
        var item=map==null?null:map.floorEntry(end);
        return item!=null && item.getValue()>=start;
    }
    private record Call(String gt,int dp,int gq,int ps) {
        boolean het() {return gt.charAt(0)!=gt.charAt(2) && (gt.charAt(1)=='|' || gt.equals("0/1") || gt.equals("1/0"));}
        boolean hom() {return gt.charAt(0)==gt.charAt(2) && gt.charAt(1)=='/';}
        int allele(int side) {
            if (gt.charAt(1)=='|' || gt.equals("0/0") || gt.equals("1/1")) return gt.charAt(2*side)-'0';
            return -1;
        }
        static Call read(String sample,List<String> fmt,int nAlt) throws IOException {
            String[] v=sample.split(":",-1);
            if (v.length>fmt.size()) throw new IOException("Extra sample FORMAT values");
            String gt=value(v,fmt,"GT");
            if (gt.length()!=3 || "/|".indexOf(gt.charAt(1))<0 || gt.charAt(0)<'0' || gt.charAt(0)>'0'+nAlt
                    || gt.charAt(2)<'0' || gt.charAt(2)>'0'+nAlt)
                throw new IOException("Supply complete diploid genotype indices within ALT, found "+gt);
            String ps=value(v,fmt,"PS");
            return new Call(gt,unsigned(value(v,fmt,"DP"),"DP"),unsigned(value(v,fmt,"GQ"),"GQ"),
                    ps.equals(".")?-1:unsigned(ps,"PS"));
        }
        private static String value(String[] v,List<String> fmt,String name) {
            int i=fmt.indexOf(name);
            return i<v.length?v[i]:".";
        }
    }
    private record Site(int start,int end,String ref,String alt,Call child,Call parent,int side,String fail) {}
    private static final String NA="NA", DN="de_novo", OTHER="on_other_parent_haplotype", UNCERTAIN="uncertain",
            MULTI="on_multi_denovo_haplotype", FAILED="failed_QC";
    private static final class Evidence {
        final int[] h=new int[4];
        int hetHom,hetHet,homHet;
        void add(Site site) {
            Call c=site.child,p=site.parent;
            for (int i=0;i<4;i++) {
                int x=c.allele(i/2),y=p.allele(i%2);
                if (x>=0 && y>=0 && x!=y) h[i]++;
            }
            if (c.het() && p.hom()) hetHom++;
            if (c.het() && p.het()) hetHet++;
            if (c.hom() && p.het()) homHet++;
        }
        int min(int side) {return Math.min(h[side*2],h[side*2+1]);}
        int best() {return Math.min(min(0),min(1));}
        int worst() {return Math.max(min(0),min(1));}
        String label(int side,Settings s) {
            int match=min(0)<=s.ibd?0:1;
            if (best()>s.ibd || worst()<=s.nonIbd || Math.max(h[2*match],h[2*match+1])<=s.ibd) return UNCERTAIN;
            return match==side?DN:OTHER;
        }
    }
    private static List<Region> spans(List<Site> sites,boolean child) throws IOException {
        Map<Integer,Region> blocks=new LinkedHashMap<>();
        for (var site:sites) {
            int ps=(child?site.child:site.parent).ps;
            if (ps<0 || !site.fail.equals(NA)) continue;
            Region old=blocks.get(ps);
            blocks.put(ps,new Region(old==null?site.start:old.start,site.end));
        }
        int last=0;
        for (var region:blocks.values()) {
            if (region.start<=last) throw new IOException("Overlapping phase sets in "+(child?"proband":"parent")+
                    ". Supply unambiguous phase blocks.");
            last=region.end;
        }
        return new ArrayList<>(blocks.values());
    }
    private static List<Region> intersect(List<Region> child,List<Region> parent) {
        List<Region> shared=new ArrayList<>();
        int a=0,b=0;
        while (a<child.size() && b<parent.size()) {
            var x=child.get(a);
            var y=parent.get(b);
            int left=Math.max(x.start,y.start),right=Math.min(x.end,y.end);
            if (left<=right) shared.add(new Region(left,right));
            if (x.end<=y.end) a++;
            if (x.end>=y.end) b++;
        }
        return shared;
    }
    private static final class Results {
        final Settings s;
        final VariantScoreAnalysis.TableWriter writer;
        final Map<String,Integer> totals=new LinkedHashMap<>();
        long blocks,passed,records,ignoredPhased,unphased;
        Results(Settings s,VariantScoreAnalysis.TableWriter writer) {
            this.s=s;
            this.writer=writer;
            for (var name:List.of(DN,OTHER,UNCERTAIN,MULTI,FAILED)) totals.put(name,0);
        }
        void chromosome(String chr,List<Site> sites,TreeMap<Integer,Integer> excluded) throws IOException {
            var regions=intersect(spans(sites,true),spans(sites,false));
            blocks+=regions.size();
            int i=0;
            for (var region:regions) {
                while (i<sites.size() && sites.get(i).end<region.start) outside(chr,sites.get(i++),excluded);
                int begin=i;
                while (i<sites.size() && sites.get(i).start<=region.end) i++;
                block(chr,sites.subList(begin,i),region,excluded);
            }
            while (i<sites.size()) outside(chr,sites.get(i++),excluded);
        }
        void outside(String chr,Site site,TreeMap<Integer,Integer> excluded) throws IOException {
            if (site.side>=0) emit(chr,site,null,FAILED,site.fail.equals(NA)?"no_haplotype_block_overlap":site.fail,
                    null,0,excluded);
        }
        String qc(Site site,Region group) {
            if (!site.fail.equals(NA)) return site.fail;
            if (group.end-group.start+1<=s.width) return "in_small_haplotype_block";
            if (site.end<group.start+s.boundary || site.start>group.end-s.boundary)
                return "in_haplotype_block_boundary";
            return NA;
        }
        void block(String chr,List<Site> sites,Region group,TreeMap<Integer,Integer> excluded) throws IOException {
            // A candidate is evidence for the other orientation only. The original also
            // removes same-side candidates at the boundary before counting mismatches.
            Evidence[] ev={new Evidence(),new Evidence()};
            int[] eligible=new int[2];
            for (var site:sites) {
                if (!site.fail.equals(NA)) continue;
                if (site.side>=0 && qc(site,group).equals(NA)) eligible[site.side]++;
                for (int side=0;side<2;side++) if (site.side!=side) ev[side].add(site);
            }
            for (var site:sites) {
                if (site.side<0) continue;
                String fail=qc(site,group);
                Evidence e=fail.equals(NA)?ev[site.side]:null;
                String label=e==null?FAILED:e.label(site.side,s);
                int count=label.equals(DN)?eligible[site.side]:0;
                emit(chr,site,group,count>1?MULTI:label,fail,e,count,excluded);
            }
        }
        void emit(String chr,Site site,Region group,String label,String fail,Evidence e,int count,
                TreeMap<Integer,Integer> excluded) throws IOException {
            if (overlap(excluded,site.start,site.end)) {
                fail="classified_"+label+"_in_problematic_region";
                label=FAILED;
            }
            totals.merge(label,1,Integer::sum);
            Call c=site.child,p=site.parent;
            writer.printRecord(chr,site.start,site.end,site.ref,site.alt,c.gt,p.gt,c.dp,p.dp,c.gq,p.gq,
                    group==null?NA:group.start,group==null?NA:group.end,site.side==0?"left":"right",
                    p.gt.equals("0/0")?1:0,label,fail,e==null?NA:e.best(),e==null?NA:e.worst(),
                    e==null?NA:e.hetHom,e==null?NA:e.hetHet,e==null?NA:e.homHet,count==0?NA:count);
        }
        Site parse(String[] f,int childIndex,TreeMap<Integer,Integer> targets,boolean targeted) throws IOException {
            int start=positive(f[1],"POS");
            if (!bases(f[3])) throw new IOException("Use literal REF alleles");
            String[] alts=f[4].split(",",-1);
            if (alts.length>4 || !Arrays.stream(alts).allMatch(DuoNovoCli::bases))
                throw new IOException("Use one through four literal ALT alleles");
            int end=Math.addExact(start,f[3].length()-1);
            List<String> fmt=Arrays.asList(f[8].split(":",-1));
            if (!fmt.containsAll(List.of("GT","DP","GQ","PS")) || new HashSet<>(fmt).size()!=fmt.size())
                throw new IOException("Provide unique FORMAT keys including GT, DP, GQ and PS");
            Call c=Call.read(f[childIndex],fmt,alts.length),p=Call.read(f[19-childIndex],fmt,alts.length);
            boolean dp=Math.min(c.dp,p.dp)<s.depth,gq=Math.min(c.gq,p.gq)<s.gq;
            String fail=dp?(gq?"low_depth_and_GQ":"low_depth"):(gq?"low_GQ":NA);
            records++;
            if (!dp && !gq) passed++;
            int side=-1;
            if (c.gt.equals("1|0") || c.gt.equals("0|1")) {
                if (p.gt.equals("0/0")) side=c.gt.equals("1|0")?0:1;
                else if (s.both && p.gt.equals("1/1")) side=c.gt.equals("0|1")?0:1;
                else if (p.gt.equals("0|0") || (s.both && p.gt.equals("1|1"))) ignoredPhased++;
            }
            if (c.allele(0)<0 || p.allele(0)<0) unphased++;
            if (targeted && !overlap(targets,start,end)) side=-1;
            return new Site(start,end,f[3],f[4],c,p,side,fail);
        }
    }
    private static boolean bases(String x) {
        if (x.isEmpty()) return false;
        for (int i=0;i<x.length();i++) if ("ACGTNacgtn".indexOf(x.charAt(i))<0) return false;
        return true;
    }
    private static void classify(Map<String,String> o,Path dir,Map<String,Object> m,List<String> warnings)
            throws IOException {
        Settings s=Settings.read(o);
        String proband=FollowupSupport.required(o,"proband");
        var source=input(o,"vcf");
        var targets=bed(o,"targets",m);
        var excluded=bed(o,"exclude",m);
        Results results;
        try (var reader=FollowupSupport.textReader(source.path());
             var writer=output(dir,"candidates.tsv","chrom","start","end","ref","alt","phasing_proband","phasing_parent",
                     "depth_proband","depth_parent","GQ_proband","GQ_parent","block_start","block_end","orientation",
                     "tested_allele","duoNovo_classification","QC_fail_step","IBD_hamming_distance","non_IBD_hamming_distance",
                     "supporting_counts_het_hom","supporting_counts_het_het","supporting_counts_hom_het",
                     "n_de_novo_same_orientation_same_PS")) {
            String line;
            do {line=reader.readLine();} while (line!=null && line.startsWith("##"));
            if (line==null || !line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"))
                throw new IOException("Supply a VCF header with two samples");
            String[] header=line.split("\t",-1);
            if (header.length!=11 || header[9].isBlank() || header[10].isBlank() || header[9].equals(header[10]))
                throw new IOException("Require exactly two distinct nonblank VCF sample IDs");
            int child=header[9].equals(proband)?9:header[10].equals(proband)?10:-1;
            if (child<0) throw new IOException("Specify the exact proband ID in --proband");
            results=new Results(s,writer);
            String chr=null;
            Set<String> seen=new HashSet<>();
            List<Site> sites=new ArrayList<>();
            while ((line=reader.readLine())!=null) {
                String[] f=line.split("\t",-1);
                if (f.length!=11 || f[0].isBlank()) throw new IOException("Malformed VCF at record "+(results.records+1));
                if (!f[0].equals(chr)) {
                    if (!seen.add(f[0])) throw new IOException("Group records by chromosome");
                    if (chr!=null) results.chromosome(chr,sites,excluded.get(chr));
                    chr=f[0];
                    sites.clear();
                }
                Site site=results.parse(f,child,targets.get(chr),!targets.isEmpty());
                if (!sites.isEmpty() && sites.get(sites.size()-1).end>=site.start)
                    throw new IOException("Sort VCF and resolve overlapping records at "+chr+":"+site.start);
                sites.add(site);
            }
            if (chr!=null) results.chromosome(chr,sites,excluded.get(chr));
            if (results.passed==0) throw new IOException("No records pass depth and genotype quality thresholds");
            for (var map:List.of(targets,excluded)) {
                if (!map.isEmpty() && Collections.disjoint(map.keySet(),seen))
                    throw new IOException("No common chromosome names between VCF and BED");
            }
        }
        source.check();
        try (var summary=output(dir,"summary.tsv","classification","count")) {
            for (var e:results.totals.entrySet()) summary.printRecord(e.getKey(),e.getValue());
        }
        if (results.totals.values().stream().allMatch(n->n==0))
            warnings.add("No eligible candidate genotypes. Check the sample, parental GT notation, target intervals and phase.");
        if (results.ignoredPhased>0)
            warnings.add(results.ignoredPhased+" phased homozygous parental GT rows do not qualify. Check the original 0/0 or 1/1 convention.");
        if (results.unphased>0)
            warnings.add(results.unphased+" rows have unresolved haplotypes. Missing comparisons contribute no mismatches.");
        if (results.totals.get(FAILED)>0)
            warnings.add("Inspect QC_fail_step. This command retains every low-depth or low-GQ candidate as failed QC.");
        warnings.add("Research classification only. Review uncertain and multiple calls and verify parental origin independently.");
        m.put("vcf_sha256",source.sha256());
        m.put("records",results.records);
        m.put("quality_passing_records",results.passed);
        m.put("shared_blocks",results.blocks);
        m.put("parameters",s.toString());
        m.put("classification_counts",results.totals);
        m.put("reference_revision","c10f6e540d2db85c3a72247c2c722e052b6f6c55");
    }
}
