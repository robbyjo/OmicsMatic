/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.genetics.EagleGenotypes;

/** Compare phased diploid allele pairs on matched markers in two VCFs. */
final class Shapeit4Native {
    static final Set<String> OPTIONS = Set.of("estimated","truth","out");
    static final String HELP = """
            shapeit4 evaluate --estimated FILE.vcf[.gz] --truth FILE.vcf[.gz] --out NEW
              Supply two sorted VCFs on the same build and named samples in common. Compares exact
              biallelic DNA keys on human chromosomes 1-22 and X. Observed haploid calls are excluded.
              Genotype concordance ignores allele order. Switch error compares successive concordant
              heterozygotes phased by both sources within each chromosome/estimated-PS/truth-PS pair.
              Outputs summary.tsv, samples.tsv, membership.tsv, blocks.tsv, switches.tsv and unmatched.tsv.
            """;
    private static final String[] COLUMNS={"sample","matched_calls","missing_genotypes","nondiploid_genotypes",
            "paired_genotypes","concordant_genotypes","discordant_genotypes","genotype_concordance",
            "concordant_heterozygotes","unphased_heterozygotes","ambiguous_position_heterozygotes",
            "phased_heterozygotes","phase_blocks","switch_opportunities","switch_errors","switch_error_rate"};
    private Shapeit4Native() { }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("SHAPEIT4","evaluate",options,out,err,
                    (dir,manifest,warnings)->evaluate(options,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See shapeit4 evaluate --help.");
            return 2;
        }
    }

    private record Position(int rank,String chrom,int bp) implements Comparable<Position> {
        public int compareTo(Position other) {
            int order=Integer.compare(rank,other.rank);
            if (order==0) order=chrom.compareTo(other.chrom);
            return order==0 ? Integer.compare(bp,other.bp) : order;
        }
    }
    private record Alleles(String ref,String alt) { }
    private record PS(String estimated,String truth) { }
    private record Sample(String name,int estimated,int truth) { }
    private record Call(EagleGenotypes.Call gt,String ps) { }

    private static final class Cursor {
        final BufferedReader reader;
        final String role;
        final String[] samples;
        final VariantScoreAnalysis.TableWriter unmatched;
        Position pos;
        String[] row;
        long records, rejected;

        Cursor(BufferedReader reader,String role,VariantScoreAnalysis.TableWriter unmatched) throws IOException {
            this.reader=reader;
            this.role=role;
            this.unmatched=unmatched;
            samples=TopmedImputationAudit.header(reader);
            advance();
        }
        void exclude(String[] f,String reason) throws IOException {
            unmatched.printRecord(role,f[0],f[1],f[2],f[3],f[4],reason);
            rejected++;
        }
        void advance() throws IOException {
            for (String line;(line=reader.readLine())!=null;) {
                records++;
                String[] f=line.split("\t",-1);
                if (f.length!=9+samples.length) throw new IOException(role+" VCF row "+records+" has incorrect width");
                int bp;
                try { bp=Integer.parseInt(f[1]); }
                catch (NumberFormatException ex) { throw new IOException("Invalid "+role+" VCF position at row "+records); }
                if (bp<1 || f[0].isBlank() || f[0].equals(".")) throw new IOException("Invalid "+role+" coordinate at row "+records);
                String chr=f[0].startsWith("chr") ? f[0].substring(3):f[0];
                int rank;
                if (chr.equals("X")) rank=23;
                else {
                    try { rank=Integer.parseInt(chr); } catch (NumberFormatException ex) { rank=0; }
                    if (rank<1 || rank>22 || !Integer.toString(rank).equals(chr)) {
                        exclude(f,"UNSUPPORTED_CONTIG"); continue;
                    }
                }
                var next=new Position(rank,f[0],bp);
                if (pos!=null && pos.compareTo(next)>0) throw new IOException("Sort "+role+" by chromosome and position before "+f[0]+":"+bp);
                pos=next;
                if (f[4].contains(",")) { exclude(f,"MULTIALLELIC"); continue; }
                if (!dna(f[3]) || !dna(f[4]) || f[3].equalsIgnoreCase(f[4])) {
                    exclude(f,"NON_LITERAL_OR_IDENTICAL_ALLELES"); continue;
                }
                row=f;
                return;
            }
            pos=null;
            row=null;
        }
        Map<Alleles,List<String[]>> take(Position point) throws IOException {
            var group=new LinkedHashMap<Alleles,List<String[]>>();
            while (point.equals(pos) && row!=null) {
                group.computeIfAbsent(new Alleles(row[3],row[4]),k->new ArrayList<>()).add(row);
                advance();
            }
            return group;
        }
    }
    private static boolean dna(String allele) {
        if (allele.isEmpty()) return false;
        for (int i=0;i<allele.length();i++) if ("ACGTacgt".indexOf(allele.charAt(i))<0) return false;
        return true;
    }
    private static final class Block {
        long informative, errors;
        int first, last;
        boolean previous;
        Block(int first) { this.first=first; }
    }
    private static final class Metrics {
        long matched,missing,nondiploid,paired,concordant,het,unphased,ambiguous,phased,blocks,opportunities,switches;
        void print(VariantScoreAnalysis.TableWriter writer,String label) throws IOException {
            writer.printRecord(label,matched,missing,nondiploid,paired,concordant,paired-concordant,
                    rate(concordant,paired),het,unphased,ambiguous,phased,blocks,opportunities,switches,rate(switches,opportunities));
        }
        void add(Metrics m) {
            matched+=m.matched; missing+=m.missing; nondiploid+=m.nondiploid; paired+=m.paired; concordant+=m.concordant;
            het+=m.het; unphased+=m.unphased; ambiguous+=m.ambiguous; phased+=m.phased;
            blocks+=m.blocks; opportunities+=m.opportunities; switches+=m.switches;
        }
    }
    private static Object rate(long numerator,long denominator) { return denominator==0 ? "NA" : (double)numerator/denominator; }

    private static final class Evaluation {
        final Sample sample;
        final Metrics totals=new Metrics();
        final Map<PS,Block> blocks=new LinkedHashMap<>();

        Evaluation(Sample sample) { this.sample=sample; }

        void add(Position p,Call estimate,Call truth,boolean sharedCoordinate,VariantScoreAnalysis.TableWriter switches)
                throws IOException {
            totals.matched++;
            if (estimate.gt==null || truth.gt==null || estimate.gt.missing() || truth.gt.missing()) { totals.missing++; return; }
            if (estimate.gt.ploidy()!=2 || truth.gt.ploidy()!=2) { totals.nondiploid++; return; }
            totals.paired++;
            var a=estimate.gt.alleles();
            var b=truth.gt.alleles();
            int dosage=a.get(0)+a.get(1);
            if (dosage!=b.get(0)+b.get(1)) return;
            totals.concordant++;
            if (dosage!=1) return;
            totals.het++;
            if (!estimate.gt.phased() || !truth.gt.phased()) { totals.unphased++; return; }
            if (sharedCoordinate) { totals.ambiguous++; return; }
            totals.phased++;
            PS ps=new PS(estimate.ps,truth.ps);
            Block block=blocks.computeIfAbsent(ps,x->new Block(p.bp));
            boolean orientation=a.get(0).equals(b.get(0));
            if (block.informative==0) totals.blocks++;
            else {
                totals.opportunities++;
                if (orientation!=block.previous) {
                    totals.switches++; block.errors++;
                    switches.printRecord(sample.name,p.chrom,ps.estimated,ps.truth,block.last,p.bp);
                }
            }
            block.previous=orientation;
            block.last=p.bp;
            block.informative++;
        }
        void finishChrom(String chrom,VariantScoreAnalysis.TableWriter output) throws IOException {
            for (var entry:blocks.entrySet()) {
                var key=entry.getKey(); var b=entry.getValue();
                output.printRecord(sample.name,chrom,key.estimated,key.truth,b.first,b.last,b.informative,
                        b.informative-1,b.errors,rate(b.errors,b.informative-1));
            }
            blocks.clear();
        }
    }

    private record Layout(List<String> format,int gt,int ps) {
        static Layout read(String[] row,String locus) throws IOException {
            var fmt=TopmedImputationAudit.format(row[8],locus);
            return new Layout(fmt,fmt.indexOf("GT"),fmt.indexOf("PS"));
        }
        Call call(String raw,String locus) throws IOException {
            if (gt<0) return new Call(null,".");
            String[] values=TopmedImputationAudit.values(raw,format,locus);
            String set=TopmedImputationAudit.field(values,ps);
            if (set.isBlank()) throw new IOException("Blank phase set at "+locus);
            return new Call(EagleGenotypes.parse(TopmedImputationAudit.field(values,gt),1),set);
        }
    }

    private static List<Evaluation> samples(String[] estimate,String[] truth,VariantScoreAnalysis.TableWriter membership)
            throws IOException {
        var index=new HashMap<String,Integer>();
        for (int j=0;j<truth.length;j++) index.put(truth[j],9+j);
        var shared=new ArrayList<Evaluation>();
        for (int i=0;i<estimate.length;i++) {
            var j=index.remove(estimate[i]);
            membership.printRecord(estimate[i],j==null ? "ESTIMATED_ONLY" : "SHARED");
            if (j!=null) shared.add(new Evaluation(new Sample(estimate[i],9+i,j)));
        }
        for (String id:truth) if (index.containsKey(id)) membership.printRecord(id,"TRUTH_ONLY");
        return shared;
    }
    private static Path input(Map<String,String> opts,String key) {
        return Path.of(FollowupSupport.required(opts,key));
    }
    private static void evaluate(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        Path estimated=input(opts,"estimated"), truth=input(opts,"truth");
        if (Files.isSameFile(estimated,truth)) throw new IOException("Supply independent phased estimates and truth files");
        String estimationHash=FollowupSupport.hash(estimated), truthHash=FollowupSupport.hash(truth);
        var total=new Metrics();
        try (var estimateStream=IntogenTables.reader(estimated); var truthStream=IntogenTables.reader(truth);
             var excluded=VariantScoreAnalysis.output(out,"unmatched.tsv","source","chrom","pos","id","ref","alt","reason");
             var membership=VariantScoreAnalysis.output(out,"membership.tsv","sample","membership");
             var bySample=VariantScoreAnalysis.output(out,"samples.tsv",COLUMNS);
             var combined=VariantScoreAnalysis.output(out,"summary.tsv",COLUMNS);
             var byBlock=VariantScoreAnalysis.output(out,"blocks.tsv","sample","chrom","estimated_PS","truth_PS","first_pos",
                     "last_pos","phased_heterozygotes","switch_opportunities","switch_errors","switch_error_rate");
             var switches=VariantScoreAnalysis.output(out,"switches.tsv","sample","chrom","estimated_PS","truth_PS","previous_pos","current_pos")) {
            var a=new Cursor(estimateStream,"ESTIMATED",excluded);
            var b=new Cursor(truthStream,"TRUTH",excluded);
            var shared=samples(a.samples,b.samples,membership);
            String chrom="";
            long matched=0;
            while (a.pos!=null || b.pos!=null) {
                Position p=b.pos==null || a.pos!=null && a.pos.compareTo(b.pos)<=0 ? a.pos : b.pos;
                if (!p.chrom.equals(chrom)) {
                    for (var s:shared) s.finishChrom(chrom,byBlock);
                    chrom=p.chrom;
                }
                var left=a.take(p); var right=b.take(p);
                var keys=new java.util.LinkedHashSet<>(left.keySet());
                keys.addAll(right.keySet());
                var common=new ArrayList<Alleles>();
                for (var key:keys) {
                    var l=left.getOrDefault(key,List.of()); var r=right.getOrDefault(key,List.of());
                    if (l.size()==1 && r.size()==1) { common.add(key); continue; }
                    String reason;
                    if (l.size()>1 || r.size()>1) reason="DUPLICATE_KEY";
                    else reason=left.isEmpty() || right.isEmpty() ? "POSITION_ABSENT" : "ALLELE_MISMATCH";
                    for (String[] row:l) a.exclude(row,reason);
                    for (String[] row:r) b.exclude(row,reason);
                }
                matched+=common.size();
                for (var key:common) {
                    var l=left.get(key).get(0); var r=right.get(key).get(0);
                    String locus=p.chrom+":"+p.bp;
                    var lf=Layout.read(l,locus); var rf=Layout.read(r,locus);
                    for (var s:shared)
                        s.add(p,lf.call(l[s.sample.estimated],locus),rf.call(r[s.sample.truth],locus),common.size()>1,switches);
                }
            }
            for (var s:shared) {
                s.finishChrom(chrom,byBlock);
                s.totals.print(bySample,s.sample.name);
                total.add(s.totals);
            }
            total.print(combined,"ALL");
            manifest.put("shared_samples",shared.size());
            manifest.put("matched_variant_keys",matched);
            manifest.put("estimated_records",a.records);
            manifest.put("truth_records",b.records);
            manifest.put("estimated_excluded",a.rejected);
            manifest.put("truth_excluded",b.rejected);
            if (total.opportunities==0) warnings.add("No comparable phase transitions. Check sample IDs, allele alignment, phasing and block overlap.");
        }
        if (!estimationHash.equals(FollowupSupport.hash(estimated)) || !truthHash.equals(FollowupSupport.hash(truth)))
            throw new IOException("Input changed during evaluation");
        manifest.put("estimated_sha256",estimationHash);
        manifest.put("truth_sha256",truthHash);
    }
}
