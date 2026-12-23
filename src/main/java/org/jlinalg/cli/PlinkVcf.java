/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.genetics.PlinkBedDataset.Sample;
import static org.jlinalg.cli.AnalysisFileSupport.Pin;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Stream human PLINK 1.9 hard calls into VCF 4.2 without changing the source assembly. */
final class PlinkVcf {
    private PlinkVcf() {}

    static final Set<String> ALLOWED = Set.of("task","options-file","out","bfile","bed","bim","fam",
            "mode","genome-build","ukb-qc","sample-id","layout","chr-style");
    static final String HELP = """
        plink-tools --task vcf --bfile PREFIX --genome-build GRCh37|GRCh38 --out NEW
          --mode keep|major|r036|r047 [--ukb-qc ukb_snp_qc.txt]
          [--sample-id fid-iid|iid|fid] [--layout combined|split] [--chr-style numeric|chrM]
        Instead of --bfile, supply --bed FILE --bim FILE --fam FILE.
        keep uses BIM A2 as REF. major puts the founder major allele first.
        r036 selects phasing inputs on 1..22 and X. r047 uses QC REF and omits XY.
        Both study modes require GRCh37 and Resource 1955. No lift-over or phasing.
        Outputs contain genotypes and sample identifiers. Keep private.
        Review markers.tsv, WARNINGS.md and docs/literature/plink-vcf.md.
        """;

    private static final Pattern SPACE=Pattern.compile("[ \\t]+");
    private static final Pattern DNA=Pattern.compile("[ACGTN]+");
    private static final String[] DIPLOID={"1/1","./.","0/1","0/0"};
    private static final String[] HAPLOID={"1",".",null,"0"};

    private record Settings(String mode,String sampleId,boolean split,boolean prefix) {
        boolean study() { return mode.equals("r036") || mode.equals("r047"); }
        String label(int chr) {
            if (!prefix) return Integer.toString(chr);
            return switch(chr) {
                case 23 -> "chrX"; case 24 -> "chrY"; case 25 -> "chrXY"; case 26 -> "chrM";
                default -> "chr"+chr;
            };
        }
        static Settings parse(Map<String,String> opts) throws IOException {
            String mode=required(opts,"mode"), build=required(opts,"genome-build");
            if (!Set.of("r036","r047","major","keep").contains(mode)
                    || !Set.of("GRCh37","GRCh38").contains(build))
                throw new IOException("Check --mode and --genome-build");
            boolean array=mode.equals("r047"),study=array||mode.equals("r036");
            String sample=opts.getOrDefault("sample-id",array?"iid":"fid-iid");
            String layout=opts.getOrDefault("layout",study?"split":"combined");
            String style=opts.getOrDefault("chr-style",array?"chrM":"numeric");
            if (!Set.of("fid-iid","iid","fid").contains(sample) || !Set.of("split","combined").contains(layout)
                    || !Set.of("numeric","chrM").contains(style))
                throw new IOException("Check --sample-id, --layout and --chr-style");
            if (study!=opts.containsKey("ukb-qc") || study && !build.equals("GRCh37"))
                throw new IOException("Supply --ukb-qc only for r036 or r047 and declare the source GRCh37 assembly");
            if (study && !layout.equals("split") || array && (!sample.equals("iid") || !style.equals("chrM")))
                throw new IOException("Study modes need split output. R047 uses IID and chrM naming");
            return new Settings(mode,sample,layout.equals("split"),style.equals("chrM"));
        }
    }

    private record Marker(int chr,int bp,String ref,String alt,boolean phase) {}
    private record Site(String id,int chr,int bp,String a1,String a2,Marker qc,String reason) {}

    private static int chromosome(String raw) throws IOException {
        String token=raw.startsWith("chr")?raw.substring(3):raw;
        return switch (token) {
            case "X" -> 23; case "Y" -> 24; case "XY" -> 25; case "M","MT" -> 26;
            default -> {
                int n=Integer.parseInt(token);
                if (n<1 || n>26 || !Integer.toString(n).equals(token))
                    throw new IOException("Use human chromosome codes 1 to 26, X, Y, XY or MT");
                yield n;
            }
        };
    }

    private static int position(String value) throws IOException {
        int n=Integer.parseInt(value);
        if (n<1 || n>2147483646) throw new IOException("Require a positive PLINK base position");
        return n;
    }

    private static void alleles(String id,String a,String b) throws IOException {
        if (a.equals(b) || !DNA.matcher(a).matches() || !DNA.matcher(b).matches())
            throw new IOException("Resolve both uppercase DNA alleles before converting "+id);
    }

    private static Map<String,Marker> markers(Pin source) throws IOException {
        if (source==null) return Map.of();
        var data=new HashMap<String,Marker>();
        try (var in=textReader(source.path())) {
            String header=in.readLine();
            if (header==null) throw new IOException("Empty Resource 1955 table");
            var names=Arrays.asList(SPACE.split(header.strip()));
            int[] k=new int[7];
            int n=0;
            // Unrelated loading columns in the original resource repeat a heading.
            for (String name:List.of("rs_id","chromosome","position","allele1_ref","allele2_alt","strand","in_Phasing_Input")) {
                if (Collections.frequency(names,name)!=1) throw new IOException("Require one Resource 1955 column "+name);
                k[n++]=names.indexOf(name);
            }
            for (String line;(line=in.readLine())!=null;) {
                var fields=SPACE.split(line.strip());
                if (fields.length!=names.size()) throw new IOException("Inconsistent Resource 1955 row "+(data.size()+2));
                String id=fields[k[0]],ref=fields[k[3]],alt=fields[k[4]],flag=fields[k[6]];
                if (!fields[k[5]].equals("+") || !(flag.equals("0") || flag.equals("1")))
                    throw new IOException("Check strand and binary phasing flag at "+id);
                alleles(id,ref,alt);
                var m=new Marker(chromosome(fields[k[1]]),position(fields[k[2]]),ref,alt,flag.equals("1"));
                if (data.putIfAbsent(id,m)!=null) throw new IOException("Duplicate QC rs_id "+id);
                if (data.size()>1_000_000) throw new IOException("Check Resource 1955 version and row count");
            }
        }
        if (data.isEmpty()) throw new IOException("No marker QC records");
        return data;
    }

    private static Site site(String line,Settings settings,Map<String,Marker> markers) throws IOException {
        String[] f=SPACE.split(line.strip());
        if (f.length!=6) throw new IOException("Require six BIM columns");
        int chr=chromosome(f[0]),bp=position(f[3]);
        String id=f[1],a=f[4],b=f[5],reason="KEPT";
        if (id.equals(".") || id.contains(";")) throw new IOException("Use distinct VCF marker identifiers without semicolons");
        Marker m=markers.get(id);
        if (settings.study() && chr==25) reason="OMIT_XY";
        else if (settings.mode.equals("r036") && chr>23) reason="OUTSIDE_R036";
        else {
            alleles(id,a,b);
            if (settings.study()) {
                if (m==null) throw new IOException("Marker absent from QC rs_id field: "+id);
                if (m.chr!=chr || m.bp!=bp || !(m.ref.equals(a) && m.alt.equals(b) || m.ref.equals(b) && m.alt.equals(a)))
                    throw new IOException("Marker QC coordinate or allele mismatch at "+id+". Check build and strand");
                if (settings.mode.equals("r036") && !m.phase) reason="NOT_PHASING_INPUT";
            }
        }
        return new Site(id,chr,bp,a,b,m,reason);
    }

    private static final class Contig {
        final int chr;
        final String label,file;
        int last;
        long variants,maleHets,nonmaleY;
        boolean diploid;
        Contig(int chr,Settings s) {
            this.chr=chr; label=s.label(chr);
            file=s.split?label+".vcf":"genotypes.vcf";
        }
    }

    private static int code(byte[] row,int i) { return (row[i>>>2] >>> (2*(i&3))) & 3; }

    // PLINK chooses the width of X/Y calls for the entire recode invocation.
    private static List<Contig> scan(Path bim,PlinkBedDataset bed,Settings settings,Map<String,Marker> qc,
                                     List<String> warnings) throws IOException {
        List<Contig> groups=new ArrayList<>();
        boolean[] seen=new boolean[27];
        var ids=new HashSet<String>();
        Contig group=null;
        long ordinal=0,filteredXHets=0;
        int[] ends=new int[27];
        var samples=bed.samples();
        try (var input=Files.newBufferedReader(bim)) {
            for (String line;(line=input.readLine())!=null;) {
                if (line.isBlank()) continue;
                long index=ordinal++;
                Site v=site(line,settings,qc);
                // R036 recoded before phasing selection. The original chromosome
                // end and even an excluded male X heterozygote affect the export.
                if (v.bp<ends[v.chr]) throw new IOException("Sort BED and BIM together by position before export");
                ends[v.chr]=v.bp;
                if (v.chr==23 && v.reason.equals("NOT_PHASING_INPUT")) {
                    byte[] row=bed.readPackedRow(index);
                    for (int j=0;j<samples.size();j++)
                        if (samples.get(j).sex()==1 && code(row,j)==2) filteredXHets++;
                }
                if (!v.reason.equals("KEPT")) continue;
                if (!ids.add(v.id)) throw new IOException("Duplicate retained marker "+v.id);
                if (group==null || group.chr!=v.chr) {
                    if (seen[v.chr]) throw new IOException("Group BIM/BED rows by chromosome before export");
                    seen[v.chr]=true;
                    group=new Contig(v.chr,settings);
                    groups.add(group);
                }
                group.variants++;
                if (v.chr!=23 && v.chr!=24) continue;
                byte[] row=bed.readPackedRow(index);
                for (int j=0;j<samples.size();j++) {
                    int gt=code(row,j);
                    if (samples.get(j).sex()==1) {
                        if (gt==2) group.maleHets++;
                    } else if (v.chr==24 && gt!=1) group.nonmaleY++;
                }
            }
        }
        if (ordinal!=bed.variantCount()) throw new IOException("BIM row count changed");
        if (groups.isEmpty()) throw new Unavailable("No markers remain. Check chromosome codes and phasing eligibility");
        boolean any=false;
        for (var g:groups) {
            g.last=ends[g.chr];
            if (g.chr==23 && filteredXHets>0) {
                g.maleHets+=filteredXHets;
                warnings.add("WARNING. "+filteredXHets+" male X heterozygotes were at excluded phasing markers. "
                        +"R036 performs recoding before filtering. Inspect the original chromosome.");
            }
            g.diploid=g.maleHets+g.nonmaleY>0;
            any|=g.diploid;
            if (g.diploid) warnings.add("WARNING. "+g.label+" has "+g.maleHets+" heterozygous male calls and "
                    +g.nonmaleY+" Y calls without recorded male sex. Check sex and pseudoautosomal coding. "
                    +"PLINK preserves the calls and uses diploid notation for X/Y in this "
                    +(settings.split?"chromosome file.":"combined export."));
        }
        if (!settings.split && any) for (var g:groups) g.diploid=true;
        return groups;
    }

    private static List<String> sampleNames(List<Sample> samples,Settings settings,List<String> warnings) throws IOException {
        var unique=new HashSet<String>();
        List<String> names=new ArrayList<>();
        boolean ambiguous=false;
        for (Sample p:samples) {
            String name=switch(settings.sampleId) {
                case "iid" -> p.individualId();
                case "fid" -> p.familyId();
                default -> p.familyId()+"_"+p.individualId();
            };
            if (name.equals(".") || !unique.add(name)) throw new IOException("Missing or repeated output sample ID. Check --sample-id");
            names.add(name);
            ambiguous|=p.individualId().contains("_") || p.familyId().contains("_");
        }
        if (ambiguous && settings.sampleId.equals("fid-iid"))
            warnings.add("WARNING. IDs contain underscores. Keep the original FAM for exact identification.");
        return names;
    }

    private static void header(BufferedWriter out,List<Contig> contigs,List<String> names) throws IOException {
        out.write("##fileformat=VCFv4.2\n##source=OmicsMatic\n");
        for (var g:contigs) out.write("##contig=<ID="+g.label+",length="+(g.last+1L)+">\n");
        out.write("##INFO=<ID=PR,Number=0,Type=Flag,Description=\"Provisional reference allele\">\n"
                +"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                +"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
        for (String name:names) { out.write('\t'); out.write(name); }
        out.write('\n');
    }

    private static boolean useA1(Site v,byte[] row,List<Sample> samples,Settings settings) {
        if (settings.mode.equals("r047")) return v.qc.ref.equals(v.a1);
        if (settings.mode.equals("keep")) return false;
        // Equal counts of A1 and A2 (including no observations) preserve BIM A2.
        int excess=0;
        for (int i=0;i<samples.size();i++) {
            var p=samples.get(i);
            if (!p.founder() || v.chr==24 && p.sex()!=1) continue;
            int copies=v.chr==24 || v.chr==26 || v.chr==23 && p.sex()==1 ? 1 : 2;
            int gt=code(row,i);
            if (gt==0) excess+=copies;
            else if (gt==3) excess-=copies;
        }
        return excess>0;
    }

    private static int genotypes(char[] buffer,Contig g,byte[] row,boolean reverse,List<Sample> samples) {
        int n=0;
        for (int i=0;i<samples.size();i++) {
            boolean single=!g.diploid && (g.chr==24 || g.chr==23 && samples.get(i).sex()==1);
            int gt=code(row,i);
            if (reverse && (gt==0 || gt==3)) gt=3-gt;
            String text=(single?HAPLOID:DIPLOID)[gt];
            if (text==null) throw new IllegalStateException("Unexpected change in haploid calls");
            buffer[n++]='\t';
            text.getChars(0,text.length(),buffer,n);
            n+=text.length();
        }
        buffer[n++]='\n';
        return n;
    }

    private static void export(Path dir,Path bim,PlinkBedDataset bed,Map<String,Marker> qc,
                               Settings settings,List<Contig> contigs,List<String> names,
                               Map<String,Object> manifest) throws IOException {
        var samples=bed.samples();
        char[] buffer=new char[4*names.size()+1];
        long ordinal=0,kept=0,reversed=0,remaining=0;
        var counts=new TreeMap<String,Long>();
        int next=0;
        Contig g=null;
        BufferedWriter vcf=null;
        try (var in=Files.newBufferedReader(bim);
             var report=output(dir,"markers.tsv","bim_row","id","chromosome","bp","status","file","ref","alt","ref_from")) {
            for (String line;(line=in.readLine())!=null;) {
                if (line.isBlank()) continue;
                if (Thread.currentThread().isInterrupted()) throw new IOException("VCF export interrupted");
                Site v=site(line,settings,qc);
                ordinal++;
                counts.merge(v.reason,1L,Long::sum);
                if (!v.reason.equals("KEPT")) {
                    report.printRecord(ordinal,v.id,v.chr,v.bp,v.reason,".",".",".",".");
                    continue;
                }
                if (g==null || g.chr!=v.chr) {
                    if (remaining!=0 || next>=contigs.size() || contigs.get(next).chr!=v.chr)
                        throw new IOException("BIM chromosome blocks changed");
                    g=contigs.get(next++);
                    remaining=g.variants;
                    if (settings.split || vcf==null) {
                        if (vcf!=null) vcf.close();
                        vcf=Files.newBufferedWriter(dir.resolve(g.file),StandardOpenOption.CREATE_NEW);
                        header(vcf,settings.split?List.of(g):contigs,names);
                    }
                }
                remaining--;
                byte[] row=bed.readPackedRow(ordinal-1);
                boolean reverse=useA1(v,row,samples,settings);
                String ref=reverse?v.a1:v.a2,alt=reverse?v.a2:v.a1;
                kept++;
                if (reverse) reversed++;
                vcf.write(g.label+"\t"+v.bp+"\t"+v.id+"\t"+ref+"\t"+alt+"\t.\t.\tPR\tGT");
                vcf.write(buffer,0,genotypes(buffer,g,row,reverse,samples));
                report.printRecord(ordinal,v.id,v.chr,v.bp,v.reason,g.file,ref,alt,reverse?"A1":"A2");
            }
            if (ordinal!=bed.variantCount() || next!=contigs.size() || remaining!=0)
                throw new IOException("BIM count changed while exporting");
        } finally {
            if (vcf!=null) vcf.close();
        }
        manifest.put("marker_status",counts);
        manifest.put("exported_variants",kept);
        manifest.put("ref_from_bim_a1",reversed);
        manifest.put("sample_count",names.size());
        manifest.put("genotype_fields",Math.multiplyExact(kept,names.size()));
    }

    static int run(PlinkToolsCli.Parsed parsed,PrintStream out,PrintStream err) {
        var opts=parsed.options();
        return execute("plink-tools","vcf",opts,out,err,(dir,manifest,warnings)->{
            PlinkToolsCli.validateOptions(opts,ALLOWED);
            Settings settings=Settings.parse(opts);
            if (parsed.recipeSha256()!=null) manifest.put("options_file_sha256",parsed.recipeSha256());
            var pins=new LinkedHashMap<String,Pin>();
            for (String name:List.of("bed","bim","fam")) {
                if (opts.containsKey("bfile") && opts.containsKey(name))
                    throw new IOException("Use either --bfile or all three file paths");
                Path p=opts.containsKey("bfile")?Path.of(required(opts,"bfile")+"."+name):Path.of(required(opts,name));
                pins.put(name,Pin.read(p.toAbsolutePath().normalize()));
            }
            if (settings.study()) pins.put("ukb-qc",AnalysisFileSupport.input(opts,"ukb-qc"));
            var hashes=new LinkedHashMap<String,String>();
            pins.forEach((name,pin)->hashes.put(name,pin.sha256()));
            manifest.put("input_sha256",hashes);
            manifest.put("sample_id_style",settings.sampleId);
            manifest.put("output_layout",settings.split?"split":"combined");
            manifest.put("chromosome_style",settings.prefix?"chrM":"numeric");
            Path bim=pins.get("bim").path();
            try (var bed=PlinkBedDataset.openFiles(pins.get("bed").path(),bim,pins.get("fam").path(),Set.of(),
                    PlinkBedDataset.Limits.defaults(),PlinkBedDataset.AllelePolicy.REQUIRE_RESOLVED)) {
                var names=sampleNames(bed.samples(),settings,warnings);
                var qc=markers(pins.get("ukb-qc"));
                var contigs=scan(bim,bed,settings,qc,warnings);
                warnings.add("WARNING. Keep the VCF private. REF is provisional (PR). Verify allele coding and assembly "
                        +"against the intended genome before using this export. Contig lengths are last position plus one.");
                if (settings.study()) warnings.add("WARNING. Review exclusions in markers.tsv and confirm sample IDs. "
                        +"Study settings are reconstructed. Coordinates remain GRCh37. No lift-over or phasing was performed.");
                if (settings.mode.equals("r036")) warnings.add("WARNING. The original allele and sample ID options are "
                        +"unspecified. This export uses founder major alleles as REF. Check orientation before phasing.");
                export(dir,bim,bed,qc,settings,contigs,names,manifest);
            }
            for (var pin:pins.values()) {
                pin.check();
                if (!hash(pin.path()).equals(pin.sha256())) throw new IOException("Input changed during export");
            }
        });
    }
}
