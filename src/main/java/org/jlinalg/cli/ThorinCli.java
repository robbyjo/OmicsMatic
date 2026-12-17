/* SPDX-License-Identifier: GPL-3.0-or-later */
/* Adapted from the THORIN v1.2.0 algorithms.
MIT License

Copyright (c) 2020 Olivier Delaneau & Robin Hofmeister, University of Lausanne

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE. */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R036. Chromosome-level inheritance scaffolds from phased human family panels. */
final class ThorinCli {
    private ThorinCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args[0].equals("--help")) {
            out.println("""
                    thorin map --input families.vcf.gz --unrelated background.vcf.gz
                      --groups families.txt --map map.txt --chromosome 20
                      --profile paper|pipeline --out NEW [--effective-size 15000]
                      [--scaffold-format vcf|bcf|both]
                    Supply VCF, gzipped VCF or BCF 2.2 (.bcf) for either panel. BCF output includes
                    a CSI index. Default output is VCF. Use phased diploid GT, one autosome at a time, and unrelated background samples.
                    Group lines contain target G1=id;id G2=id (one or two groups). Map columns are
                    bp, rate, cM with a header. Check genome build and group order across chromosomes.
                    Paper phases A/B segments longer than 3 cM. Pipeline phases all A/B segments
                    and lists targets with A/B length >= 3 cM. See docs/literature/thorin.md.
                    SKIP3 restore missing files. FAIL2 correct panels, map, groups or parameters.""");
            return 0;
        }
        try {
            if (!args[0].equals("map")) throw new IOException("Select map");
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","unrelated","groups","map","chromosome","profile","effective-size","scaffold-format","out"));
            return VariantScoreAnalysis.execute("thorin","map",opts,out,err,
                    (dir,m,w)->analyse(dir,m,w,opts));
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See thorin --help.");
            return 2;
        }
    }

    record Marker(int bp, String id, String ref, String alt, BitSet alleles) {}
    record Family(String name, int target, List<String> groups, int[] donor, int[] label) {}
    record Segment(int first, int last, char state, double cm, String upd) {}
    record Counts(int familyOnly, int backgroundOnly, int differingIds) {}

    private static Path panelPath(Path input, Path projection, String chr) throws IOException {
        if (!input.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".bcf")) return input;
        ThorinBcfInput.convert(input,projection,chr);
        return projection;
    }

    static final class Panel implements Closeable {
        private static final java.util.regex.Pattern BASES=java.util.regex.Pattern.compile("[ACGTNacgtn]+");
        private static final java.util.regex.Pattern END_KEY=java.util.regex.Pattern.compile("\\s*END(?![a-zA-Z0-9_.])");
        final BufferedReader reader;
        final String chromosome;
        final Map<String,Integer> ids=new LinkedHashMap<>();
        int previous;
        Panel(Path path,String chromosome) throws IOException {
            this.chromosome=chromosome;
            reader=new BufferedReader(FollowupSupport.textReader(path));
            try {
                String header;
                do { header=reader.readLine(); } while (header!=null && header.startsWith("##"));
                if (header==null || !header.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"))
                    throw new IOException("Expected a VCF header and genotype columns");
                String[] fields=header.split("\t",-1);
                for (int i=9;i<fields.length;i++)
                    if (!fields[i].matches("[^\\s;=]+") || ids.putIfAbsent(fields[i],i-9)!=null)
                        throw new IOException("Duplicate or invalid VCF sample name");
            } catch (IOException | RuntimeException e) {
                reader.close();
                throw e;
            }
        }
        public void close() throws IOException { reader.close(); }

        // The GT-only scaffold derives its indexed span entirely from POS and REF.
        static long referenceEnd(int pos,String ref,String alt) throws IOException {
            if (!BASES.matcher(ref).matches() || !BASES.matcher(alt).matches() || ref.equalsIgnoreCase(alt))
                throw new IOException("Provide biallelic records with distinct literal A/C/G/T/N sequences at "+pos);
            return (long)pos+ref.length()-1;
        }

        private static void checkEnd(int pos,long expected,String info) throws IOException {
            if (!info.contains("END")) return;
            boolean seen=false;
            for (String field:info.split(";",-1)) {
                if (!END_KEY.matcher(field).lookingAt()) continue;
                if (seen || !field.matches("END=[0-9]+") || positive(field.substring(4),"INFO/END")!=expected)
                    throw new IOException("Require a single integer INFO/END matching the REF span at "+pos);
                seen=true;
            }
        }

        Marker next() throws IOException {
            String line;
            while ((line=reader.readLine())!=null) {
                if (!line.startsWith(chromosome+"\t")) continue;
                String[] f=line.split("\t",-1);
                if (f.length!=9+ids.size()) throw new IOException("Inconsistent VCF row width");
                int pos=positive(f[1],"position");
                if (pos<=previous) throw new IOException("Sort VCF records and resolve duplicate positions at "+pos);
                previous=pos;
                checkEnd(pos,referenceEnd(pos,f[3],f[4]),f[7]);
                if (!(f[8].equals("GT") || f[8].startsWith("GT:")))
                    throw new IOException("Expected GT as first FORMAT field at "+pos);
                BitSet bits=new BitSet(2*ids.size());
                for (int j=9;j<f.length;j++) {
                    String s=f[j];
                    if (s.length()<3 || (s.length()>3 && s.charAt(3)!=':') ||
                            (s.charAt(1)!='|' && !(s.charAt(1)=='/' && s.charAt(0)==s.charAt(2))) ||
                            (s.charAt(0)!='0' && s.charAt(0)!='1') || (s.charAt(2)!='0' && s.charAt(2)!='1'))
                        throw new IOException("Supply complete diploid GT and phase every heterozygote at "+pos);
                    if (s.charAt(0)=='1') bits.set(2*(j-9));
                    if (s.charAt(2)=='1') bits.set(2*(j-9)+1);
                }
                return new Marker(pos,f[2],f[3],f[4],bits);
            }
            return null;
        }
    }

    static Counts join(Panel left,Panel right,List<Marker> rows) throws IOException {
        if (!Collections.disjoint(left.ids.keySet(),right.ids.keySet()))
            throw new IOException("Separate the unrelated panel from family samples");
        int offset=2*left.ids.size();
        Marker a=left.next(),b=right.next();
        int onlyA=0,onlyB=0,differingIds=0;
        while (a!=null || b!=null) {
            if (b==null || (a!=null && a.bp<b.bp)) { onlyA++; a=left.next(); continue; }
            if (a==null || b.bp<a.bp) { onlyB++; b=right.next(); continue; }
            if (!a.ref.equals(b.ref) || !a.alt.equals(b.alt))
                throw new IOException("Harmonize REF/ALT at shared position "+a.bp);
            for (int j=b.alleles.nextSetBit(0);j>=0;j=b.alleles.nextSetBit(j+1)) a.alleles.set(j+offset);
            // THORIN's genotype_reader takes the marker ID from the background panel.
            if (!a.id.equals(b.id)) differingIds++;
            rows.add(new Marker(a.bp,b.id,a.ref,a.alt,a.alleles));
            a=left.next();
            b=right.next();
        }
        if (rows.size()<2) throw new IOException("Need at least two matching positions for this chromosome");
        return new Counts(onlyA,onlyB,differingIds);
    }

    static Family family(String line,Map<String,Integer> ids,int backgrounds) throws IOException {
        String[] f=line.trim().split("\\s+");
        if (f.length<2 || f.length>3 || !ids.containsKey(f[0]))
            throw new IOException("Supply a known target and one or two surrogate groups");
        var groups=new ArrayList<String>();
        var assignment=new TreeMap<Integer,Integer>();
        for (int j=1;j<f.length;j++) {
            String[] item=f[j].split("=",-1);
            if (item.length!=2 || !Set.of("G1","G2").contains(item[0]) ||
                    (f.length==3 && !item[0].equals("G"+j)))
                throw new IOException("Use G1 or G2 alone, or G1 then G2");
            groups.add(item[0]);
            for (String source:item[1].split(";",-1)) {
                Integer index=ids.get(source);
                if (index==null || source.equals(f[0]) || assignment.putIfAbsent(index,j-1)!=null)
                    throw new IOException("Check for missing, repeated or self-referential surrogate IDs");
            }
        }
        for (int j=0;j<backgrounds;j++) assignment.put(ids.size()+j,groups.size());
        groups.add("HOLE");
        int[] donor=new int[2*assignment.size()], label=new int[donor.length];
        int n=0;
        for (var e:assignment.entrySet()) for (int k=0;k<2;k++) {
            donor[n]=2*e.getKey()+k;
            label[n++]=e.getValue();
        }
        return new Family(f[0],2*ids.get(f[0]),List.copyOf(groups),donor,label);
    }

    static double[] distances(Path path,List<Marker> sites,List<String> warnings) throws IOException {
        var map=new TreeMap<Integer,Double>();
        try (var rd=new BufferedReader(FollowupSupport.textReader(path))) {
            String head=rd.readLine();
            if (head==null || head.trim().split("\\s+").length!=3 || head.trim().matches("[0-9]+\\s+.*"))
                throw new IOException("Supply a three-column map with header, bp first and cM last");
            String row;
            while ((row=rd.readLine())!=null) {
                String[] f=row.trim().split("\\s+");
                if (f.length!=3) throw new IOException("Expected three map columns");
                int bp=Integer.parseInt(f[0]);
                double cm=number(f[2],"cM");
                if (bp<0 || cm<0 || (!map.isEmpty() && (bp<=map.lastKey() || cm<map.lastEntry().getValue())))
                    throw new IOException("Map bp must increase and cM must never decrease");
                map.put(bp,cm);
            }
        }
        if (map.size()<2) throw new IOException("Need at least two genetic map rows");
        double[] cm=new double[sites.size()];
        int outside=0;
        double slope=(map.lastEntry().getValue()-map.firstEntry().getValue())/(map.lastKey()-map.firstKey());
        for (int i=0;i<cm.length;i++) {
            int bp=sites.get(i).bp;
            var lo=map.floorEntry(bp);
            var hi=map.ceilingEntry(bp);
            if (lo==null || hi==null) {
                outside++;
                var anchor=lo==null ? hi : lo;
                cm[i]=anchor.getValue()+(bp-anchor.getKey())*slope;
            } else if (lo.getKey()==bp) cm[i]=lo.getValue();
            else cm[i]=lo.getValue()+(hi.getValue()-lo.getValue())/(hi.getKey()-lo.getKey())*(bp-lo.getKey());
            if (!Double.isFinite(cm[i])) throw new IOException("Nonfinite interpolated distance");
        }
        if (outside>0) warnings.add("Extrapolated "+outside+" positions with the map's mean rate. Check map coverage.");
        double base=cm[0];
        for (int i=0;i<cm.length;i++) cm[i]-=base;
        return cm;
    }

    static double[] transitions(double[] cm,int ne,int haplotypes) {
        double[] tr=new double[cm.length-1];
        for (int i=0;i<tr.length;i++) {
            double step=cm[i+1]-cm[i];
            tr[i]=-Math.expm1(-0.04*ne*(step>0?step:0.00001)/haplotypes);
        }
        return tr;
    }

    static float emission(BitSet pattern,int target,int source) {
        return pattern.get(target)==pattern.get(source) ? .9999f : .0001f;
    }

    // Sum and store single-precision values in VCF sample order, as in v1.2.
    static float advance(BitSet obs,int target,int[] donors,double change,float[] last,float total,float[] next) {
        double keep=(1-change)/total, refresh=change/donors.length;
        float sum=0;
        for (int i=0;i<donors.length;i++) {
            next[i]=(float)((last[i]*keep+refresh)*emission(obs,target,donors[i]));
            sum+=next[i];
        }
        return sum;
    }

    // Save forward rows at block boundaries and recompute the interiors on the reverse pass.
    // This keeps O(sqrt(markers) * donor haplotypes) forward values per target.
    static float[] posterior(List<Marker> sites,Family f,int phase,double[] change) throws IOException {
        int n=sites.size(),d=f.donor.length,g=f.groups.size(),id=f.target+phase;
        int width=(int)Math.ceil(Math.sqrt(n)),blocks=1+(n-1)/width;
        float[][] saved=new float[blocks][];
        float[] totals=new float[n],row=new float[d];
        for (int i=0;i<n;i++) {
            totals[i]=advance(sites.get(i).alleles,id,f.donor,i==0?1:change[i-1],row,i==0?1:totals[i-1],row);
            if (i%width==0) saved[i/width]=row.clone();
        }

        float[][] alpha=new float[width][d];
        float[] beta=new float[d],probs=new float[Math.multiplyExact(n,g)];
        Arrays.fill(beta,1);
        double previous=1;
        for (int block=blocks-1;block>=0;block--) {
            int start=block*width,end=Math.min(n,start+width);
            alpha[0]=saved[block];
            for (int i=start+1;i<end;i++)
                advance(sites.get(i).alleles,id,f.donor,change[i-1],alpha[i-start-1],totals[i-1],alpha[i-start]);
            for (int i=end-1;i>=start;i--) {
                BitSet here=sites.get(i).alleles, next=i+1<n ? sites.get(i+1).alleles : null;
                double scale=next==null?0:(1-change[i])/previous;
                double sumBeta=0;
                float sum=0;
                for (int j=0;j<d;j++) {
                    int donor=f.donor[j];
                    if (next!=null) beta[j]=(float)(beta[j]*scale*emission(next,id,donor)+change[i]);
                    sumBeta+=emission(here,id,donor)*beta[j];
                    float val=alpha[i-start][j]*beta[j];
                    probs[i*g+f.label[j]]+=val;
                    sum+=val;
                }
                if (!(sum>0) || !Float.isFinite(sum)) throw new IOException("Unstable copying probabilities");
                for (int j=0;j<g;j++) probs[i*g+j]/=sum;
                previous=sumBeta/d;
            }
        }
        return probs;
    }

    static List<Segment> segments(Family f,double[] cm,float[] h0,float[] h1) {
        int groups=f.groups.size(), first=0, state=-1;
        float d1=0,d2=0;
        var segments=new ArrayList<Segment>();
        for (int i=0;i<cm.length;i++) {
            int j=i*groups;
            float x=h0[j], y=h1[j], u=h0[j+groups-1], v=h1[j+groups-1];
            float a,b,c=u*v,d;
            if (groups==3) {
                float r=h0[j+1],s=h1[j+1];
                a=x*s+x*v+s*u;
                b=r*y+r*v+y*u;
                d=x*y+r*s;
                // Upstream adds this site's evidence before closing the preceding segment.
                d1+=x*y;
                d2+=r*s;
            } else {
                boolean g1=f.groups.get(0).equals("G1");
                a=g1?x*v:y*u;
                b=g1?y*u:x*v;
                d=x*y;
            }
            float total=a+b+c+d;
            float[] score={a/total,b/total,c/total,d/total};
            int winner=0;
            for (int k=1;k<4;k++) if (score[k]>score[winner]) winner=k;
            if (winner!=state && i>0) {
                String upd=state!=3?"U":groups==2?"G":d1>d2?"G1":"G2";
                segments.add(new Segment(first,i-1,(char)('A'+state),(float)(cm[i]-cm[first]),upd));
                first=i;
                d1=d2=0;
            }
            state=winner;
        }
        // The original terminal D branch compares the two accumulators even for one group.
        String upd=state!=3?"U":d1>d2?"G1":"G2";
        segments.add(new Segment(first,cm.length-1,(char)('A'+state),cm[cm.length-1]-cm[first],upd));
        return segments;
    }

    static boolean informative(Segment s) { return s.state=='A' || s.state=='B'; }
    static boolean phase(Segment s,boolean paper) {
        return informative(s) && (!paper || (float)s.cm>3f);
    }
    static boolean listTarget(Segment s,boolean paper) {
        // The released shell pipeline selects IDs by testing the text printed by C++ (%g).
        return informative(s) && (paper ? (float)s.cm>3f :
                Double.parseDouble(String.format(Locale.ROOT,"%.6g",s.cm))>=3);
    }

    static void analyse(Path dir,Map<String,Object> meta,List<String> warnings,Map<String,String> opts)
            throws Exception {
        var inputs=new LinkedHashMap<String,Pin>();
        for (String key:List.of("input","unrelated","map","groups")) {
            var pin=input(opts,key);
            meta.put(key+"_sha256",pin.sha256());
            inputs.put(key,pin);
        }
        String chr=FollowupSupport.required(opts,"chromosome");
        if (!chr.matches("(?:chr)?(?:[1-9]|1[0-9]|2[0-2])")) throw new IOException("Select a single human autosome");
        String profile=FollowupSupport.required(opts,"profile");
        if (!Set.of("paper","pipeline").contains(profile)) throw new IOException("Choose paper or pipeline");
        boolean paper=profile.equals("paper");
        String format=opts.getOrDefault("scaffold-format","vcf");
        if (!Set.of("vcf","bcf","both").contains(format))
            throw new IOException("Choose --scaffold-format vcf, bcf or both");
        meta.put("scaffold_format",format);
        int ne=FollowupSupport.integer(opts,"effective-size",15000,1,Integer.MAX_VALUE);
        var sites=new ArrayList<Marker>();
        var families=new ArrayList<Family>();
        int haplotypes;
        Path familyVcf=dir.resolve("family-projection.vcf");
        Path backgroundVcf=dir.resolve("background-projection.vcf");
        try (var left=new Panel(panelPath(inputs.get("input").path(),familyVcf,chr),chr);
             var right=new Panel(panelPath(inputs.get("unrelated").path(),backgroundVcf,chr),chr);
             var groups=new BufferedReader(FollowupSupport.textReader(inputs.get("groups").path()))) {
            var counts=join(left,right,sites);
            meta.put("differing_ids",counts.differingIds);
            if (counts.differingIds!=0)
                warnings.add("Marker IDs differ at "+counts.differingIds+" shared sites. Check the background IDs used for the scaffold.");
            meta.put("family_only",counts.familyOnly);
            meta.put("background_only",counts.backgroundOnly);
            if (counts.familyOnly!=0 || counts.backgroundOnly!=0)
                warnings.add("Only shared sites were analysed. Check family-only and background-only counts in the manifest.");
            haplotypes=2*(left.ids.size()+right.ids.size());
            Set<String> targets=new HashSet<>();
            String line;
            while ((line=groups.readLine())!=null) {
                Family f=family(line,left.ids,right.ids.size());
                if (!targets.add(f.name)) throw new IOException("Duplicate focal individual");
                families.add(f);
            }
        } finally {
            try { Files.deleteIfExists(familyVcf); }
            finally { Files.deleteIfExists(backgroundVcf); }
        }
        if (families.isEmpty()) throw new IOException("Provide at least one surrogate grouping");
        if (families.stream().anyMatch(f->f.groups.size()==2))
            warnings.add("Single surrogate group detected. This command follows the THORIN v1.2.0 source. "
                    +"Its bundled static executable gave different single-group segments. Check your reference build.");
        double[] cm=distances(inputs.get("map").path(),sites,warnings);
        double[] changes=transitions(cm,ne,haplotypes);
        meta.put("tag","THORIN v1.2.0");
        meta.put("sites",sites.size());
        meta.put("targets",families.size());
        meta.put("panel_haplotypes",haplotypes);
        meta.put("effective_size",ne);
        meta.put("scaffold_threshold",paper?"length > 3 cM":"all A/B segments");
        warnings.add("G1 and G2 are surrogate groups. Keep their order stable across chromosomes. Assign maternal and paternal sides separately.");
        warnings.add("D and UPD are upstream state codes. Do not interpret them as clinical findings.");
        if (!paper) warnings.add("Pipeline phases every A/B segment. Only the target list uses the 3 cM cutoff.");
        long phased=0;
        Set<String> listed=new TreeSet<>();
        BitSet[] keep=new BitSet[families.size()], flip=new BitSet[families.size()];
        try (var p=Files.newBufferedWriter(dir.resolve("probabilities.tsv"));
             var seg=Files.newBufferedWriter(dir.resolve("segments.tsv"))) {
            p.write("target\tposition\thaplotype\tgroup\tprobability\n");
            seg.write("CHR\tstart\tend\tProb\tlength_CM\ttarget\tUPD\n");
            for (int t=0;t<families.size();t++) {
                var f=families.get(t);
                float[][] prob={posterior(sites,f,0,changes),posterior(sites,f,1,changes)};
                keep[t]=new BitSet();
                flip[t]=new BitSet();
                for (int i=0;i<sites.size();i++) for (int h=0;h<2;h++) for (int g=0;g<f.groups.size();g++)
                    p.write(f.name+"\t"+sites.get(i).bp+"\t"+h+"\t"+f.groups.get(g)+"\t"+prob[h][i*f.groups.size()+g]+"\n");
                for (var s:segments(f,cm,prob[0],prob[1])) {
                    seg.write(chr+"\t"+sites.get(s.first).bp+"\t"+sites.get(s.last).bp+"\t"+s.state+"\t"+s.cm+
                            "\t"+f.name+"\t"+s.upd+"\n");
                    if (listTarget(s,paper)) listed.add(f.name);
                    if (phase(s,paper)) {
                        (s.state=='A'?keep[t]:flip[t]).set(s.first,s.last+1);
                        phased+=s.last-s.first+1;
                    }
                }
            }
        }
        Files.write(dir.resolve("scaffolded_samples.txt"),listed);
        if (listed.isEmpty()) warnings.add("No targets met the sample-list cutoff. Check panel coverage, group membership and map units.");
        meta.put("listed_targets",listed.size());
        meta.put("phased_calls",phased);
        try (var out=Files.newBufferedWriter(dir.resolve("scaffold.vcf"))) {
            out.write("##fileformat=VCFv4.2\n##contig=<ID="+chr+">\n");
            out.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
            out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
            for (Family f:families) out.write("\t"+f.name);
            out.write("\n");
            for (int i=0;i<sites.size();i++) {
                var site=sites.get(i);
                out.write(chr+"\t"+site.bp+"\t"+site.id+"\t"+site.ref+"\t"+site.alt+"\t.\t.\t.\tGT");
                for (int t=0;t<families.size();t++) {
                    int k=families.get(t).target;
                    char a=site.alleles.get(k)?'1':'0', b=site.alleles.get(k+1)?'1':'0';
                    out.write('\t');
                    out.write(flip[t].get(i)?b:a);
                    out.write(flip[t].get(i)||keep[t].get(i)?'|':'/');
                    out.write(flip[t].get(i)?a:b);
                }
                out.write("\n");
            }
        }
        if (!format.equals("vcf")) {
            Path vcf=dir.resolve("scaffold.vcf"), bcf=dir.resolve("scaffold.bcf");
            ThorinBcfWriter.write(vcf,bcf);
            ThorinCsi.index(bcf,dir.resolve("scaffold.bcf.csi"));
            if (format.equals("bcf")) Files.delete(vcf);
        }
        for (var file:inputs.values()) file.check();
    }
}
