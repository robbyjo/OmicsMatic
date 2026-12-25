/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.FollowupSupport.textReader;

/** Sample and site selection for sorted, optionally sharded human GT calls. */
final class PlinkImportVcf {
    private static final String HEADER="#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final Pattern DNA=Pattern.compile("[ACGT]{1,1000}");
    private static final Pattern AUTOSOME=Pattern.compile("(?:chr)?([1-9]|1[0-9]|2[0-2])");
    private static final Pattern DOSAGE=Pattern.compile("(^|:)(DS|GP|HDS)(:|$)");
    private static final Pattern CONTIG=Pattern.compile("^##contig=<ID=([^,>]+).*?,length=([0-9]+)(?:,|>)");
    private final PlinkMakeBed.Settings cfg;
    private final Path dir;
    private final Set<String> keep;
    private final Map<String,Integer> lengths=new HashMap<>();
    private String[] header;
    private boolean[] selected;
    private byte[] packed;
    private int count, lastChr, lastPos;
    private long records, dosageRows, filteredKept, changedIds;
    private final Map<String,Long> exclusions=new LinkedHashMap<>();

    PlinkImportVcf(PlinkMakeBed.Settings cfg,Path dir,Set<String> keep) {
        this.cfg=cfg;
        this.dir=dir;
        this.keep=keep;
    }

    int samples() { return count; }

    static boolean validId(String s) {
        return !s.isEmpty() && !s.equals(".") && !s.startsWith("#") && s.length()<=4096
                && s.chars().allMatch(c->c>=33 && c<=126);
    }

    boolean[] roster(String[] ids,List<PlinkGlmInputs.Id> oxford) throws IOException {
        if (header!=null) {
            if (!Arrays.equals(ids,header)) throw new IOException("Match all sample IDs and their order across shards");
            return selected;
        }
        if (ids.length>1_000_000) throw new IOException("Too many sample columns for this BED profile");
        var seen=new HashSet<String>();
        header=ids;
        selected=new boolean[ids.length];
        try (var fam=Files.newBufferedWriter(dir.resolve("panel.fam"));
             var qc=Files.newBufferedWriter(dir.resolve("qc-samples.tsv"));
             var pca=Files.newBufferedWriter(dir.resolve("pca-samples.tsv"))) {
            qc.write("fid\tiid\tinclude\tgroup\n");
            pca.write("fid\tiid\tfit\tfrequency_reference\n");
            for (int i=0;i<ids.length;i++) {
                String id=ids[i];
                if (!validId(id) || id.equals("0") || !seen.add(id))
                    throw new IOException("Invalid or repeated IID in sample column "+(i+1));
                if (keep!=null && !keep.contains(id)) continue;
                count++;
                selected[i]=true;
                String fid=oxford==null?(cfg.doubleId()?id:"0"):oxford.get(i).fid();
                if (!validId(fid)) throw new IOException("Invalid FID in sample column "+(i+1));
                String row=fid+"\t"+id;
                fam.write(row+"\t0\t0\t0\t-9\n");
                qc.write(row+"\tyes\tunassigned\n");
                pca.write(row+"\tyes\tyes\n");
            }
        }
        if (keep!=null && count!=keep.size()) throw new IOException("Unknown IID in --keep. Check the input sample IDs");
        if (count==0) throw new IOException("Supply at least one sample");
        packed=new byte[(count+3)/4];
        return selected;
    }

    void metadata(String s) throws IOException {
        if (s.startsWith("##reference=") || s.startsWith("##contig=")) {
            String lower=s.toLowerCase(Locale.ROOT);
            boolean mismatch=cfg.build().equals("GRCh37")
                    ? lower.contains("grch38") || lower.contains("hg38")
                    : lower.contains("grch37") || lower.contains("hg19");
            if (mismatch) throw new IOException("VCF header conflicts with --genome-build");
            var m=CONTIG.matcher(s);
            if (m.find()) {
                var chr=AUTOSOME.matcher(m.group(1));
                if (chr.matches()) {
                    int n=Integer.parseInt(m.group(2));
                    Integer prev=lengths.putIfAbsent(chr.group(1),n);
                    if (n<1 || prev!=null && prev!=n) throw new IOException("Invalid or conflicting autosome lengths");
                }
            }
        }
    }

    void read(Path file,int shard,PlinkImportPanel panel) throws IOException {
        long line=1, before=records;
        try (var in=textReader(file)) {
            String s=in.readLine();
            if (s==null || !s.matches("##fileformat=VCFv4\\.[0-5]"))
                throw new IOException("Supply VCF 4 text with GT, optionally gzip compressed");
            boolean gt=false;
            while ((s=in.readLine())!=null) {
                line++;
                if (!s.startsWith("##")) break;
                if (s.startsWith("##FORMAT=<ID=GT,")) {
                    if (gt) throw new IOException("Repeated FORMAT/GT declaration");
                    gt=true;
                }
                metadata(s);
            }
            if (!gt || s==null || !s.startsWith(HEADER))
                throw new IOException("Declare FORMAT/GT and supply a tab-separated VCF header with samples");
            roster(s.substring(HEADER.length()).split("\t",-1),null);
            while ((s=in.readLine())!=null) {
                line++;
                row(s,shard,line,panel);
                records++;
            }
            if (records==before) throw new IOException("VCF shard has no variants");
        } catch (IOException | IllegalArgumentException e) {
            throw new IOException("VCF shard "+shard+", line "+line+". "+e.getMessage(),e);
        }
    }

    private String exclusion(String[] f,int chr) throws IOException {
        String reason=null;
        if (chr==0) reason="nonautosomal";
        else if (f[4].contains(",")) reason="multiallelic";
        else if (!DNA.matcher(f[3]).matches() || !DNA.matcher(f[4]).matches()) reason="unsupported_allele";
        else if (f[3].equals(f[4])) throw new IOException("Identical REF and ALT alleles");
        if (reason!=null) {
            if (cfg.sites().equals("strict"))
                throw new IOException("Unsupported site ("+reason+"). Check alleles and choose --sites explicitly");
            return reason;
        }
        if (cfg.passOnly() && !f[6].equals("PASS")) return "not_pass";
        if (cfg.sites().equals("snps") || cfg.sites().equals("nonpalindromic")) {
            if (f[3].length()!=1 || f[4].length()!=1) return "not_snp";
            if (cfg.sites().equals("nonpalindromic") && Set.of("AT","TA","CG","GC").contains(f[3]+f[4]))
                return "palindromic";
        }
        return null;
    }

    void position(int chr,int pos) throws IOException {
        if (chr<lastChr || chr==lastChr && pos<lastPos) throw new IOException("Sort input by autosome and position");
        if (pos>lengths.getOrDefault(Integer.toString(chr),Integer.MAX_VALUE)) throw new IOException("Site exceeds contig length");
        lastChr=chr;
        lastPos=pos;
    }

    private void row(String s,int shard,long line,PlinkImportPanel panel) throws IOException {
        String[] f=s.split("\t",10);
        if (f.length!=10) throw new IOException("Expected nine fixed columns followed by samples");
        for (int i=0;i<9;i++) if (f[i].isEmpty() || f[i].indexOf('\ufffd')>=0 || f[i].indexOf(' ')>=0)
            throw new IOException("Malformed VCF fixed column "+(i+1));
        var m=AUTOSOME.matcher(f[0]);
        int chr=m.matches()?Integer.parseInt(m.group(1)):0;
        int pos=Integer.parseInt(f[1]);
        if (pos<=0 || pos>Integer.MAX_VALUE-1 || !Integer.toString(pos).equals(f[1]))
            throw new IOException("Use positive canonical VCF positions");
        if (chr>0) position(chr,pos);
        String reason=exclusion(f,chr);
        String id=f[2];
        PlinkImportCalls calls=cfg.calls();
        if (reason==null) {
            if (cfg.ids().equals("all") || cfg.ids().equals("missing") && id.equals(".")) {
                id=chr+":"+pos+":"+f[3]+":"+f[4];
                if (!id.equals(f[2])) changedIds++;
            }
            if (!validId(id) || id.contains(";"))
                throw new IOException("Supply one resolved variant ID or choose --variant-id missing or all");
            if (DOSAGE.matcher(f[8]).find()) dosageRows++;
            if (!f[6].equals("PASS") && !f[6].equals(".")) filteredKept++;
            calls.format(f[8]);
        }
        Arrays.fill(packed,(byte)0);
        int begin=0, kept=0, missing=0, alt=0;
        String data=f[9];
        for (int i=0;i<selected.length;i++) {
            int end=data.indexOf('\t',begin);
            if (end<0) end=data.length();
            if (end<=begin) throw new IOException("Empty or missing sample field");
            if (reason==null && selected[i]) {
                int code;
                try { code=calls.code(data.substring(begin,end)); }
                catch (IOException | IllegalArgumentException e) {
                    throw new IOException("Sample column "+(i+1)+". "+e.getMessage(),e);
                }
                packed[kept/4]|=(byte)(code<<((kept%4)*2));
                kept++;
                if (code==1) missing++;
                if (code==0) alt+=2;
                else if (code==2) alt++;
            }
            begin=end+1;
        }
        if (begin!=data.length()+1) throw new IOException("Unexpected extra sample column");
        if (reason!=null) exclusions.merge(reason,1L,Long::sum);
        panel.add(shard,line,chr,pos,f,id,reason,packed,missing,alt);
    }

    void report(Map<String,Object> meta,List<String> warnings) {
        var calls=cfg.calls();
        meta.put("vcf_samples",header.length);
        meta.put("samples",count);
        meta.put("records",records);
        meta.put("site_exclusions",exclusions);
        meta.put("candidate_ids_changed",changedIds);
        meta.put("candidate_half_calls",calls.halfCalls());
        meta.put("candidate_phased_fields",calls.phased());
        meta.put("candidate_quality_masked_calls",calls.masked());
        meta.put("candidate_dosage_sites",dosageRows);
        if (!exclusions.isEmpty()) warnings.add("Excluded sites by rule "+exclusions+". Check sites.tsv.gz.");
        if (changedIds>0) warnings.add("Changed "+changedIds+" candidate IDs. Verify the mapping in sites.tsv.gz.");
        if (filteredKept>0) warnings.add(filteredKept+" candidate sites had VCF filter flags. Use --pass-only true to require PASS.");
        if (calls.phased()>0) warnings.add("Discarded phase from "+calls.phased()+" candidate GT fields. Retain the source for haplotype analyses.");
        if (dosageRows>0) warnings.add("Ignored dosage or probability fields at "+dosageRows+" candidate sites. Use --task dosage for DS or GP.");
        if (calls.halfCalls()>0 || calls.masked()>0)
            warnings.add("Review call policies before duplicate removal. Half calls "+calls.halfCalls()+", quality-masked calls "+calls.masked()+".");
    }
}
