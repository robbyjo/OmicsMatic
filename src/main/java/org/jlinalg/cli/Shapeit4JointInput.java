/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import org.jlinalg.genetics.VcfCsiIndex;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

/** Assemble diploid targets for regional phasing across cohorts. */
final class Shapeit4JointInput {
    private Shapeit4JointInput() { }
    static final Set<String> OPTIONS = Set.of("cohorts","region","build","sites","out");
    static final String HELP = """
            shapeit4 joint-input --cohorts LIST.tsv --region CHR[:START-END] --build BUILD
              --sites intersection|union --out NEW
              LIST.tsv columns: cohort, vcf. Supply disjoint sample IDs and the same assembly.
              Merge exact ordered biallelic alleles. An absent cohort has missing GT in union mode.
              Creates indexed joint.vcf.gz, a sample-to-cohort mapping and per-position decisions.
            """;
    private record Region(String chrom,int start,int end) {
        static Region parse(String value) throws IOException {
            var m=java.util.regex.Pattern.compile("([A-Za-z0-9_.-]+)(?::([0-9]+)-([0-9]+))?").matcher(value);
            if(!m.matches()) throw new IOException("Use CHR or CHR:START-END");
            int start=m.group(2)==null?1:Integer.parseInt(m.group(2));
            int end=m.group(3)==null?536870912:Integer.parseInt(m.group(3));
            if(start<1 || end<start || end>536870912) throw new IOException("Invalid one-based interval or CSI limit");
            return new Region(m.group(1),start,end);
        }
    }

    private static final class Cohort implements AutoCloseable {
        final String name;
        final Path file;
        final BufferedReader reader;
        final List<String> samples;
        final Region region;
        String[] record;
        int pos, previous;
        Cohort(String name,Path file,Region region) throws IOException {
            this.name=name; this.file=file; this.region=region;
            reader=FollowupSupport.textReader(file);
            try {
                String line=reader.readLine();
                if(line==null || !line.startsWith("##fileformat=VCFv4.")) throw new IOException("Expected VCF 4.x in "+file);
                do { line=reader.readLine(); } while(line!=null && line.startsWith("##"));
                if(line==null || !line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"))
                    throw new IOException("Missing genotype VCF header in "+file);
                String[] h=line.split("\t",-1);
                samples=List.copyOf(Arrays.asList(h).subList(9,h.length));
                advance();
            } catch(IOException | RuntimeException ex) { reader.close(); throw ex; }
        }
        void advance() throws IOException {
            for(String line; (line=reader.readLine())!=null;) {
                int tab=line.indexOf('\t');
                if(tab<1) throw new IOException("Invalid VCF row in "+name);
                if(!line.substring(0,tab).equals(region.chrom)) continue;
                String[] f=line.split("\t",-1);
                if(f.length!=9+samples.size()) throw new IOException("Wrong sample count in "+name);
                int current=Integer.parseInt(f[1]);
                if(current<1 || current<previous) throw new IOException("Unsorted or invalid position in "+name);
                previous=current;
                if(current<region.start || current>region.end) continue;
                pos=current; record=f; return;
            }
            record=null;
        }
        public void close() throws IOException { reader.close(); }
    }

    static void run(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path list=Path.of(FollowupSupport.required(opts,"cohorts")).toAbsolutePath().normalize();
        Region region=Region.parse(FollowupSupport.required(opts,"region"));
        String build=FollowupSupport.required(opts,"build"), mode=FollowupSupport.required(opts,"sites");
        if(!Set.of("intersection","union").contains(mode)) throw new IOException("Choose intersection or union");
        var cohorts=new ArrayList<Cohort>();
        var sampleNames=new HashSet<String>();
        var digests=new LinkedHashMap<String,String>();
        try {
            try(var input=FollowupSupport.textReader(list);
                var mapping=VariantScoreAnalysis.output(out,"samples.tsv","cohort","sample")) {
                if(!"cohort\tvcf".equals(input.readLine())) throw new IOException("Expected cohort and vcf TSV header");
                for(String line; (line=input.readLine())!=null;) {
                    String[] f=line.split("\t",-1);
                    if(f.length!=2 || f[0].isBlank() || f[1].isBlank() || digests.containsKey(f[0]))
                        throw new IOException("Expected unique cohort and nonblank VCF path");
                    Path path=list.getParent().resolve(f[1]).normalize();
                    digests.put(f[0],FollowupSupport.hash(path));
                    Cohort c=new Cohort(f[0],path,region);
                    cohorts.add(c);
                    if(c.record==null) throw new IOException("Cohort "+c.name+" has no sites in the requested interval. Check contig spelling and coordinates.");
                    for(String id:c.samples) {
                        if(id.isBlank() || !sampleNames.add(id)) throw new IOException("Empty or repeated sample ID: "+id);
                        mapping.printRecord(c.name,id);
                    }
                }
            }
            if(cohorts.size()<2) throw new IOException("Provide at least two disjoint cohorts");
            Path path=out.resolve("joint.vcf.gz");
            var totals=new LinkedHashMap<String,Long>();
            try(var vcf=new BufferedWriter(new OutputStreamWriter(new BlockCompressedOutputStream(path.toFile()),StandardCharsets.UTF_8));
                var audit=VariantScoreAnalysis.output(out,"positions.tsv","chromosome","position","cohorts_present","decision",
                        "called_diploid_genotypes","unavailable_genotypes")) {
                vcf.write("##fileformat=VCFv4.2\n##contig=<ID="+region.chrom+">\n");
                vcf.write("##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Unphased diploid target genotype\">\n");
                vcf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
                for(Cohort c:cohorts) for(String id:c.samples) vcf.write("\t"+id);
                vcf.write('\n');
                for(;;) {
                    int pos=Integer.MAX_VALUE;
                    for(Cohort c:cohorts) if(c.record!=null) pos=Math.min(pos,c.pos);
                    if(pos==Integer.MAX_VALUE) break;
                    Site site=collect(cohorts,pos);
                    String reason=site.decision(cohorts.size(),mode);
                    int called=0;
                    if(reason.equals("included")) {
                        var gt=new StringBuilder();
                        for(int i=0;i<cohorts.size();i++) {
                            String[] record=site.rows[i];
                            int index=record==null?-1:gtIndex(record[8]);
                            for(int k=0;k<cohorts.get(i).samples.size();k++) {
                                String value=record==null?"./.":unphase(record[k+9],index);
                                if(!value.equals("./.")) called++;
                                gt.append('\t').append(value);
                            }
                        }
                        if(called==0) reason="no_called_genotypes";
                        else {
                            String ids=site.ids.isEmpty()?".":String.join(";",site.ids);
                            vcf.write(region.chrom+"\t"+pos+"\t"+ids+"\t"+site.ref+"\t"+site.alt+"\t.\t.\t.\tGT");
                            vcf.append(gt); vcf.write('\n');
                        }
                    }
                    boolean counted=reason.equals("included") || reason.equals("no_called_genotypes");
                    audit.printRecord(region.chrom,pos,site.present,reason,counted?called:".",counted?sampleNames.size()-called:".");
                    totals.merge(reason,1L,Long::sum);
                }
            }
            if(!totals.containsKey("included")) throw new IOException("No eligible sites with called diploid genotypes; check the region, keys and site mode");
            VcfCsiIndex.create(path,out.resolve("joint.vcf.gz.csi"));
            for(Cohort c:cohorts) if(!digests.get(c.name).equals(FollowupSupport.hash(c.file)))
                throw new IOException("Input changed during assembly for cohort "+c.name);
            manifest.put("cohort_input_sha256",digests);
            manifest.put("assembly_as_supplied",build);
            manifest.put("position_counts",totals);
            if(totals.size()>1) warnings.add("Excluded positions are listed with their reasons in positions.tsv.");
        } finally {
            for(Cohort c:cohorts) c.close();
        }
    }

    private static final class Site {
        final String[][] rows;
        final Set<String> ids=new LinkedHashSet<>();
        int present;
        String ref,alt;
        boolean duplicatePosition,unsupported,conflict,filtered;
        Site(int n) { rows=new String[n][]; }
        String decision(int cohorts,String mode) {
            if(duplicatePosition) return "duplicate_position";
            if(unsupported) return "unsupported_alleles";
            if(conflict) return "ordered_allele_mismatch";
            if(filtered) return "input_filter";
            if(present!=cohorts && mode.equals("intersection")) return "absent_from_cohort";
            return "included";
        }
    }

    private static Site collect(List<Cohort> cohorts,int pos) throws IOException {
        var site=new Site(cohorts.size());
        for(int i=0;i<cohorts.size();i++) {
            Cohort c=cohorts.get(i);
            if(c.record==null || c.pos!=pos) continue;
            String[] f=c.record;
            site.rows[i]=f;
            site.present++;
            String ref=f[3].toUpperCase(Locale.ROOT), alt=f[4].toUpperCase(Locale.ROOT);
            if(!dna(ref) || !dna(alt) || ref.equals(alt)) site.unsupported=true;
            if(site.ref==null) { site.ref=ref; site.alt=alt; }
            else if(!site.ref.equals(ref) || !site.alt.equals(alt)) site.conflict=true;
            if(!f[6].equals("PASS") && !f[6].equals(".")) site.filtered=true;
            if(!f[2].equals(".")) site.ids.addAll(Arrays.asList(f[2].split(";")));
            c.advance();
            while(c.record!=null && c.pos==pos) { site.duplicatePosition=true; c.advance(); }
        }
        return site;
    }

    private static boolean dna(String allele) {
        if(allele.isEmpty()) return false;
        for(int i=0;i<allele.length();i++) if("ACGTN".indexOf(allele.charAt(i))<0) return false;
        return true;
    }

    private static int gtIndex(String fmt) throws IOException {
        var fields=Arrays.asList(fmt.split(":",-1));
        int index=fields.indexOf("GT");
        if(index<0 || index!=fields.lastIndexOf("GT")) throw new IOException("Expected unique FORMAT/GT on included records");
        return index;
    }

    private static String unphase(String field,int index) throws IOException {
        int start=0;
        for(int i=0;i<index;i++) {
            start=field.indexOf(':',start)+1;
            if(start==0) return "./.";
        }
        int end=field.indexOf(':',start);
        String gt=field.substring(start,end<0?field.length():end);
        if(gt.equals(".")) return "./.";
        if(gt.length()!=3 || (gt.charAt(1)!='|' && gt.charAt(1)!='/')
                || "01.".indexOf(gt.charAt(0))<0 || "01.".indexOf(gt.charAt(2))<0)
            throw new IOException("Expected a diploid biallelic GT, found "+gt);
        if(gt.charAt(0)=='.' || gt.charAt(2)=='.') return "./.";
        if(gt.charAt(0)!=gt.charAt(2)) return "0/1";
        return gt.charAt(0)=='0'?"0/0":"1/1";
    }
}
