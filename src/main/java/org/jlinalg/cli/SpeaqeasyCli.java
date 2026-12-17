/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Native RNA/DNA sample identity screen for the SPEAQeasy vignette cited by R015. */
final class SpeaqeasyCli {
    private SpeaqeasyCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                    speaqeasy concordance --rna RNA.vcf --dna DNA.vcf --samples map.tsv --out NEW
                    Use curated human GT panels and a map with assay (RNA or DNA), sample and donor columns.
                    Use unphased RNA and phased DNA GTs. Source-unsupported calls become missing with a warning.
                    Optional --rna-ids exact|example and --align ordered|by-id. First values are defaults.
                    Check flags.tsv and WARNINGS.md. No labels are changed. SKIP3 missing input. FAIL2 invalid input.
                    See docs/literature/speaqeasy.md for the scoring rules and input contract.""");
            return 0;
        }
        try {
            if (!args[0].equals("concordance")) throw new IllegalArgumentException("Select concordance");
            var options=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("rna","dna","samples","rna-ids","align","out"));
            return VariantScoreAnalysis.execute("speaqeasy","concordance",options,out,err,
                    (dir,m,w) -> analyze(options,dir,m,w));
        } catch (Exception ex) {
            err.println("FAIL2. "+ex.getMessage()+". See speaqeasy --help.");
            return 2;
        }
    }

    private record Sample(String assay, String id) {}
    private record Marker(String chrom, int pos, String ref, String alt) {}
    private record Panel(String assay, String[] samples, String[] donors, Map<String,Marker> markers,
                         List<byte[]> calls) {}
    private static final String HEADER="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final Pattern GT=Pattern.compile("(?:\\.|[0-9]+)(?:[/|](?:\\.|[0-9]+))*");

    private static Map<Sample,String> donors(Path file) throws IOException {
        var donors=new HashMap<Sample,String>();
        try (var table=open(file,"assay","sample","donor")) {
            for (var row:table) {
                String assay=field(row,"assay"), id=field(row,"sample"), donor=field(row,"donor");
                if (!Set.of("RNA","DNA").contains(assay) || Set.of("NA",".").contains(donor)
                        || donors.putIfAbsent(new Sample(assay,id),donor)!=null)
                    throw new IOException("Supply each RNA or DNA sample once with a known donor at row "+row.getRecordNumber());
            }
        }
        return donors;
    }

    private static String exampleId(String id) throws IOException {
        String[] parts=id.split("_",3);
        if (parts.length<2 || parts[0].isEmpty() || parts[1].isEmpty())
            throw new IOException("Use --rna-ids exact or supply the first two underscore-delimited fields");
        return parts[0]+"_"+parts[1];
    }

    private static byte dose(String gt, boolean rna) throws IOException {
        if (rna) {
            switch (gt) {
                case "0/0": return 0;
                case "0/1": return 1;
                case "1/1": return 2;
                case "./.": return -1;
            }
        } else {
            switch (gt) {
                case "0|0": return 0;
                case "0|1": case "1|0": return 1;
                case "1|1": return 2;
                case ".|.": return -1;
            }
        }
        if (gt.equals(".")) return -1;
        if (!GT.matcher(gt).matches()) throw new IOException("Malformed GT field in "+(rna?"RNA":"DNA")+" panel");
        return -2;
    }

    private static Panel panel(Path file, String assay, boolean example, Map<Sample,String> map,
                               Map<String,Object> m, List<String> warnings) throws IOException {
        boolean rna=assay.equals("RNA");
        var markers=new LinkedHashMap<String,Marker>();
        var calls=new ArrayList<byte[]>();
        long unsupported=0, complete=0;
        String[] ids, donors;
        try (var reader=FollowupSupport.textReader(file)) {
            String line;
            do { line=reader.readLine(); } while (line!=null && line.startsWith("##"));
            if (line==null || !line.startsWith(HEADER)) throw new IOException("Check the "+assay+" VCF header");
            ids=line.substring(HEADER.length()).split("\t",-1);
            donors=new String[ids.length];
            for (int i=0;i<ids.length;i++) {
                if (ids[i].isBlank()) throw new IOException("Empty VCF sample name");
                if (example) ids[i]=exampleId(ids[i]);
                donors[i]=map.remove(new Sample(assay,ids[i]));
                if (donors[i]==null) throw new IOException("Unmapped or duplicate "+assay+" sample "+ids[i]+". Check the sample map and --rna-ids");
            }
            while ((line=reader.readLine())!=null) {
                String[] r=line.split("\t",-1);
                int n=calls.size()+1;
                if (r.length!=9+ids.length || r[0].isBlank() || r[2].isBlank() || r[3].isBlank() || r[4].isBlank()
                        || !(r[8].equals("GT") || r[8].startsWith("GT:")))
                    throw new IOException("Check "+assay+" VCF record "+n+" for marker fields, width and GT-first FORMAT");
                int pos=positive(r[1],"POS");
                String key=r[2].equals(".") ? r[0]+":"+pos+"_"+r[3]+"/"+r[4] : r[2];
                if (markers.putIfAbsent(key,new Marker(r[0],pos,r[3],r[4]))!=null)
                    throw new IOException("Duplicate "+assay+" marker "+key);
                var row=new byte[ids.length];
                for (int i=0;i<ids.length;i++) {
                    String sample=r[9+i];
                    int colon=sample.indexOf(':');
                    row[i]=dose(colon<0?sample:sample.substring(0,colon),rna);
                    if (row[i]==-2) unsupported++;
                    if (row[i]>=0) complete++;
                }
                calls.add(row);
            }
        }
        if (complete==0) throw new IOException("No recognized "+assay+" genotypes. Supply "+(rna?"unphased RNA":"phased DNA")+" GT calls");
        if (unsupported!=0) warnings.add(assay+" panel has "+unsupported+" unsupported GT calls treated as missing. Check phase, allele order and multiallelic calls.");
        m.put(assay+"_unsupported",unsupported);
        m.put(assay+"_markers",markers.size());
        m.put(assay+"_samples",ids.length);
        return new Panel(assay,ids,donors,markers,calls);
    }

    private static final class Score {
        long n,x,y,xx,yy,xy;
        void add(int a, int b) {
            if (a<0 || b<0) return;
            n++; x+=a; y+=b; xx+=a*a; yy+=b*b; xy+=a*b;
        }
        double pearson() {
            double vx=(double)n*xx-(double)x*x, vy=(double)n*yy-(double)y*y;
            if (n<2 || vx<=0 || vy<=0) return Double.NaN;
            return ((double)n*xy-(double)x*y)/Math.sqrt(vx*vy);
        }
    }

    private static double signif(double value) {
        if (value==0) return 0;
        double scale=Math.pow(10,2-Math.floor(Math.log10(Math.abs(value))));
        return Math.rint(scale*value)/scale;
    }

    private static final String[] COLUMNS={"matrix","row_sample","col_sample","row_donor","col_donor","markers",
            "paired","pearson","signif3","decision"};

    private static void compare(Panel a, Panel b, List<byte[]> left, List<byte[]> right,
                                VariantScoreAnalysis.TableWriter all, VariantScoreAnalysis.TableWriter flags,
                                List<String> warnings, Map<String,Object> m) throws IOException {
        String name=a.assay+"_"+b.assay;
        long alerts=0, missing=0, ties=0, thin=0;
        // R flattens a correlation matrix in column-major order.
        for (int j=0;j<b.samples.length;j++) {
            for (int i=0;i<a.samples.length;i++) {
                Score s=new Score();
                for (int k=0;k<left.size();k++) s.add(left.get(k)[i],right.get(k)[j]);
                double r=s.pearson(), q=Double.isNaN(r) ? r : signif(r);
                boolean same=a.donors[i].equals(b.donors[j]);
                String decision="not_flagged";
                if (Double.isNaN(r)) { missing++; decision="undefined"; }
                else if (q==0.8) { ties++; decision="boundary"; }
                else if (same && q<0.8) decision="failed_match";
                else if (!same && q>0.8) decision="unexpected_match";
                if (s.n==2 && Double.isFinite(r)) thin++;
                Object[] fields={name,a.samples[i],b.samples[j],a.donors[i],b.donors[j],left.size(),
                        s.n,Double.isNaN(r)?"NA":r,Double.isNaN(q)?"NA":q,decision};
                all.printRecord(fields);
                if (decision.equals("failed_match") || decision.equals("unexpected_match")) {
                    alerts++;
                    flags.printRecord(fields);
                }
            }
        }
        if (missing>0) warnings.add(name+" has "+missing+" undefined correlations. Check paired counts and zero variance in correlations.tsv.");
        if (ties>0) warnings.add(name+" has "+ties+" scores rounding to 0.8. Neither strict comparison flags them.");
        if (thin>0) warnings.add(name+" has "+thin+" correlations based on only two calls. Do not use these to establish identity.");
        if (alerts>0) warnings.add(name+" has "+alerts+" flagged pairs. Review flags.tsv, call counts, replicates and donor records before changing any labels.");
        m.put(name+"_flagged",alerts);
        m.put(name+"_undefined",missing);
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> warnings) throws IOException {
        String mode=opts.getOrDefault("rna-ids","exact"), align=opts.getOrDefault("align","ordered");
        if (!Set.of("exact","example").contains(mode) || !Set.of("ordered","by-id").contains(align))
            throw new IOException("Use --rna-ids exact or example and --align ordered or by-id");
        var rp=input(opts,"rna");
        var dp=input(opts,"dna");
        var mp=input(opts,"samples");
        if (Files.isSameFile(rp.path(),dp.path())) throw new IOException("Supply separate RNA and DNA VCFs");
        var map=donors(mp.path());
        var rna=panel(rp.path(),"RNA",mode.equals("example"),map,m,warnings);
        var dna=panel(dp.path(),"DNA",false,map,m,warnings);
        if (!map.isEmpty()) throw new IOException("Remove "+map.size()+" unused rows from the sample map");
        var rindex=new HashMap<String,Integer>();
        int row=0;
        for (String key:rna.markers.keySet()) rindex.put(key,row++);
        var left=new ArrayList<byte[]>();
        var right=new ArrayList<byte[]>();
        int previous=-1;
        boolean ordered=true;
        row=0;
        for (var e:dna.markers.entrySet()) {
            int current=row++;
            Integer matched=rindex.get(e.getKey());
            if (matched==null) continue;
            if (!e.getValue().equals(rna.markers.get(e.getKey())))
                throw new IOException("Coordinate or allele mismatch for "+e.getKey()+". Harmonize reference builds and alleles first");
            if (matched<previous) ordered=false;
            previous=matched;
            left.add(dna.calls.get(current));
            right.add(rna.calls.get(matched));
        }
        if (left.size()<2) throw new IOException("Need at least two shared markers. Check IDs and assemblies");
        if (!ordered && align.equals("ordered"))
            throw new IOException("Shared marker order differs. Verify both panels, then use --align by-id to reorder explicitly");
        if (!ordered) warnings.add("Matched RNA markers to DNA order by ID. The source vignette assumes equal shared order.");
        if (dna.samples.length!=rna.samples.length)
            warnings.add("Rectangular DNA by RNA comparison. Each matrix axis uses its own sample count.");
        var rnaOnly=new HashSet<>(Arrays.asList(rna.donors));
        rnaOnly.removeAll(Arrays.asList(dna.donors));
        if (!rnaOnly.isEmpty()) warnings.add(rnaOnly.size()+" RNA donors lack a matching DNA donor. Review the sample map.");
        try (var all=output(dir,"correlations.tsv",COLUMNS); var flags=output(dir,"flags.tsv",COLUMNS)) {
            compare(dna,dna,dna.calls,dna.calls,all,flags,warnings,m);
            compare(rna,rna,rna.calls,rna.calls,all,flags,warnings,m);
            compare(dna,rna,left,right,all,flags,warnings,m);
        }
        rp.check(); dp.check(); mp.check();
        m.put("shared_markers",left.size());
        m.put("rna_ids",mode); m.put("align",align);
        m.put("rna_sha256",rp.sha256()); m.put("dna_sha256",dp.sha256()); m.put("samples_sha256",mp.sha256());
    }
}
