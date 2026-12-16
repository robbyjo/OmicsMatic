/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.*;

final class HyprcolocPrepare {
    private HyprcolocPrepare() {}
    static final Set<String> OPTIONS = Set.of("input","profile","locus","gwas","classes","build","permutations","permutation-threshold","out");
    static final String HELP = """
            hyprcoloc prepare --profile r002-gene|r002-gene-legacy|r002-gwas|aligned --input FILE.tsv[.gz] --out NEW
              For R002 specify --locus NAME, optionally --classes A,B. r002-gwas also needs --gwas GWAS.tsv.
              r002-gene requires --permutations QTLTools_DIR [--permutation-threshold 0.01].
              aligned requires --build NAME and one regional table of forward-strand effects.
              Produces betas.tsv and ses.tsv sharing exact variant and trait order, plus a variant decision table.
            """;
    private static final Pattern SOURCE = Pattern.compile("QTLs/QTLTools/(.+?)/(.+?)/.+$");
    private static final Pattern MOL_LOCUS = Pattern.compile("(.+?)_(.+?)_.+_(.+?)$");
    private static final Pattern GWAS_LOCUS = Pattern.compile("(.+?)_(.+?)_N_N_(.+)$");
    private record Stats(double beta, double se) {}
    private record Site(String chr, long pos) {}
    private record Mol(Site site, String a1, String a2, Map<String,Stats> values) {}
    private record Gwas(String a1, String a2, Stats stats) {}
    private record MatrixRow(String variant, double[] betas, double[] ses) {}
    private record Cell(Site site, String trait) {}
    private static final class Panel {
        final TreeMap<String,Mol> variants = new TreeMap<>();
        final TreeSet<String> traits = new TreeSet<>();
        final Set<Cell> firstByPosition = new HashSet<>();
        long selected, repeated, signedFlips;
    }
    @FunctionalInterface private interface Read { void accept(CSVRecord row) throws IOException; }
    private static void read(Path path, List<String> columns, Read consumer) throws IOException {
        var format = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get();
        try (var input=FollowupSupport.textReader(path); var parser=format.parse(input)) {
            var names=parser.getHeaderNames();
            if (new HashSet<>(names).size()!=names.size() || !names.containsAll(columns))
                throw new IOException("Expected unique TSV fields including " + columns + " in " + path);
            for (var row:parser) {
                if (row.size()!=names.size()) throw new IOException("Wrong field count in " + path + " row " + row.getRecordNumber());
                consumer.accept(row);
            }
        }
    }
    private static double number(String text) throws IOException {
        if (text.isEmpty() || text.equals(".") || text.equals("NA") || text.equals("NaN")) return Double.NaN;
        try {
            double x=Double.parseDouble(text);
            if (Double.isFinite(x)) return x;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a finite effect/SE or a missing value, found " + text);
    }
    private static Stats stats(CSVRecord row, String se) throws IOException {
        return new Stats(number(row.get("beta")),number(row.get(se)));
    }
    private static String label(String text,String field) throws IOException {
        if (text.isBlank() || text.equals("NA") || text.contains("\t") || text.contains("\n") || text.contains("\r"))
            throw new IOException("Missing or invalid " + field);
        return text;
    }
    private static long position(String text) throws IOException {
        try {
            long x=Long.parseLong(text);
            if (x>0) return x;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a positive genomic position: " + text);
    }
    private static void molecular(Path path, String locus, Set<String> classes, boolean withGwas, Set<String> selectedTraits, Panel panel) throws IOException {
        read(path,List.of("gwas_locus","source_file","phenotype","snp","beta","beta_se"),r -> {
            String name = r.get("gwas_locus");
            if (withGwas) name = MOL_LOCUS.matcher(name).replaceFirst("$1_$2_$3");
            if (!name.equals(locus)) return;
            String type=SOURCE.matcher(r.get("source_file")).replaceFirst("$1");
            if (!classes.isEmpty() && !classes.contains(type)) return;
            String trait=label(type,"class")+";"+label(r.get("phenotype"),"phenotype");
            if(selectedTraits!=null && !selectedTraits.contains(trait)) return;
            String variant=label(r.get("snp"),"snp");
            Site site=null; String a1="",a2="";
            panel.traits.add(trait); panel.selected++;
            if (withGwas) {
                String[] key=variant.split(":",-1);
                if (key.length!=4) throw new IOException("Expected CHROM:POS:A1:A2 in R002 snp field: "+variant);
                site=new Site("chr"+key[0],position(key[1])); a1=key[2]; a2=key[3];
                if (!panel.firstByPosition.add(new Cell(site,trait))) { panel.repeated++; return; }
            }
            Mol v=panel.variants.get(variant);
            if(v==null) { v=new Mol(site,a1,a2,new HashMap<>());panel.variants.put(variant,v); }
            if(v.values.containsKey(trait)) { panel.repeated++;return; }
            v.values.put(trait,stats(r,"beta_se"));
        });
    }

    private static Map<Site,List<Gwas>> gwas(Path file,String locus) throws IOException {
        var records=new HashMap<Site,List<Gwas>>();
        read(file,List.of("chrom","start","loci","beta","SE","A1","A2"),r -> {
            if (!GWAS_LOCUS.matcher(r.get("loci")).replaceFirst("$1_$2_$3").equals(locus)) return;
            Site site=new Site(r.get("chrom"),position(r.get("start")));
            records.computeIfAbsent(site,k->new ArrayList<>()).add(new Gwas(r.get("A1"),r.get("A2"),stats(r,"SE")));
        });
        return records;
    }

    private static Set<String> selectedPhenotypes(Map<String,String> opts, String locus, Set<String> classes,
            Map<String,Object> manifest) throws IOException {
        Path root=Path.of(FollowupSupport.required(opts,"permutations"));
        if(!Files.isDirectory(root)) throw new IOException("Supply the QTLTools directory with per-class PermutationPassForColoc.txt.gz files");
        double threshold=FollowupSupport.number(opts,"permutation-threshold",0.01);
        if(!(threshold>0 && threshold<=1)) throw new IOException("Set --permutation-threshold in (0,1]");
        var selected=new TreeSet<String>();
        var sources=new TreeMap<String,String>();
        try(var dirs=Files.list(root)) {
            for(Path dir:dirs.filter(Files::isDirectory).sorted().toList()) {
                String type=dir.getFileName().toString();
                if(!classes.isEmpty() && !classes.contains(type)) continue;
                Path file=dir.resolve("PermutationPassForColoc.txt.gz");
                if(!Files.isRegularFile(file)) continue;
                String hash=FollowupSupport.hash(file);
                var format=CSVFormat.DEFAULT.builder().setDelimiter(' ').setHeader().setSkipHeaderRecord(true).get();
                try(var in=FollowupSupport.textReader(file);var records=format.parse(in)) {
                    var names=records.getHeaderNames();
                    if(!names.containsAll(List.of("phe_id","adj_emp_pval")) || names.size()!=new HashSet<>(names).size())
                        throw new IOException("Expected phe_id and adj_emp_pval in "+file);
                    for(var r:records) {
                        if(r.size()!=names.size()) throw new IOException("Malformed permutation row in "+file);
                        double p=number(r.get("adj_emp_pval"));
                        if(p<0 || p>1) throw new IOException("Invalid adjusted empirical p-value in "+file);
                        if(!(p<threshold)) continue;
                        String value=r.get("phe_id").replaceFirst("(.+):(.+)","$1;$2");
                        int sep=value.indexOf(';');
                        if(sep>0 && value.substring(sep+1).equals(locus))
                            selected.add(type+";"+value.substring(0,sep));
                    }
                }
                if(!hash.equals(FollowupSupport.hash(file))) throw new IOException("Permutation file changed: "+file);
                sources.put(type,hash);
            }
        }
        if(sources.isEmpty() || !sources.keySet().containsAll(classes)) throw new IOException("Missing selected permutation class files in "+root);
        if(selected.isEmpty()) throw new IOException("No phenotype passes the adjusted empirical p-value threshold for "+locus);
        manifest.put("permutation_threshold",threshold);
        manifest.put("permutation_sources_sha256",sources);
        manifest.put("permutation_pass_traits",selected.size());
        return selected;
    }

    private static List<Double> signature(MatrixRow row) {
        var values=new ArrayList<Double>(row.betas.length*2);
        for(double value:row.betas) values.add(value==0 ? 0d : value);
        for(double value:row.ses) values.add(value==0 ? 0d : value);
        return values;
    }

    private static void aligned(Path file,Panel panel) throws IOException {
        read(file,List.of("chr","pos","ref","alt","effect_allele","other_allele","trait","beta","se"),r -> {
            String chr=label(r.get("chr"),"chr"), trait=label(r.get("trait"),"trait");
            String ref=r.get("ref").toUpperCase(Locale.ROOT), alt=r.get("alt").toUpperCase(Locale.ROOT);
            if(!ref.matches("[ACGT]+") || !alt.matches("[ACGT]+") || ref.equals(alt))
                throw new IOException("Supply normalized biallelic REF/ALT for "+chr+":"+r.get("pos"));
            Site site=new Site(chr,position(r.get("pos")));
            String variant=chr+":"+site.pos+":"+ref+":"+alt;
            String effect=r.get("effect_allele").toUpperCase(Locale.ROOT),other=r.get("other_allele").toUpperCase(Locale.ROOT);
            boolean flip=effect.equals(ref) && other.equals(alt);
            if(!flip && !(effect.equals(alt) && other.equals(ref))) throw new IOException("Effect alleles disagree with REF/ALT at "+variant+" in "+trait);
            Stats value=stats(r,"se");
            if(value.se<=0) throw new IOException("SE must be positive at "+variant+" in "+trait);
            if(flip) {value=new Stats(-value.beta,value.se);panel.signedFlips++;}
            var v=panel.variants.computeIfAbsent(variant,k->new Mol(site,ref,alt,new HashMap<>()));
            if(v.values.putIfAbsent(trait,value)!=null) throw new IOException("Duplicate variant and trait: "+variant+" / "+trait);
            panel.traits.add(trait);panel.selected++;
        });
    }
    static void run(Map<String,String> opts,Path out,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String profile=FollowupSupport.required(opts,"profile");
        if(!Set.of("aligned","r002-gene","r002-gene-legacy","r002-gwas").contains(profile)) throw new IOException("Choose aligned, r002-gene, r002-gene-legacy or r002-gwas");
        boolean align=profile.equals("aligned"), withGwas=profile.equals("r002-gwas"), activeGene=profile.equals("r002-gene");
        if(opts.containsKey("permutations")!=activeGene || (!activeGene && opts.containsKey("permutation-threshold")))
            throw new IOException("Only the released r002-gene workflow requires --permutations QTLTools_DIR");
        if(opts.containsKey("gwas")!=withGwas || (align && (opts.containsKey("locus") || opts.containsKey("classes"))))
            throw new IOException("Check --gwas, --locus and --classes for the requested profile");
        if(align || opts.containsKey("build")) manifest.put("assembly_as_supplied",FollowupSupport.required(opts,"build"));
        String locus=align?"":FollowupSupport.required(opts,"locus");
        Path file=Path.of(FollowupSupport.required(opts,"input"));
        String digest=FollowupSupport.hash(file);
        var panel=new Panel();
        if(align) aligned(file,panel);
        else {
            var classes=new HashSet<String>();
            if(opts.containsKey("classes")) for(String name:opts.get("classes").split(",",-1)) classes.add(label(name.trim(),"trait class"));
            Set<String> selectedTraits=activeGene?selectedPhenotypes(opts,locus,classes,manifest):null;
            molecular(file,locus,classes,withGwas,selectedTraits,panel);
        }
        if(!digest.equals(FollowupSupport.hash(file))) throw new IOException("Input changed during preparation");
        manifest.put("summary_sha256",digest);
        var traits=new ArrayList<>(panel.traits);
        Map<Site,List<Gwas>> studies=Map.of();
        if(withGwas) {
            if(panel.traits.contains(locus)) throw new IOException("GWAS label conflicts with a molecular trait");
            Path gw=Path.of(FollowupSupport.required(opts,"gwas"));String hash=FollowupSupport.hash(gw);
            studies=gwas(gw,locus);
            if(!hash.equals(FollowupSupport.hash(gw))) throw new IOException("GWAS file changed during preparation");
            manifest.put("gwas_sha256",hash);traits.add(locus);
        }
        if(traits.contains("variant")) throw new IOException("Trait name collides with variant header");
        if(traits.size()<2 || panel.traits.isEmpty()) throw new IOException("Need at least two selected traits at the locus");
        var matched=new ArrayList<MatrixRow>();
        long unknown=0, swapped=0, identical=0, incomplete=0;
        var signatures=new HashSet<List<Double>>();
        try(var audit=VariantScoreAnalysis.output(out,"variants.tsv","variant","decision","gwas_alleles")) {
            for(var item:panel.variants.entrySet()) {
                String key=item.getKey();Mol v=item.getValue();
                double[] b=new double[traits.size()], se=new double[b.length];
                boolean allB=true,allSe=true;
                for(int i=0;i<panel.traits.size();i++) {
                    Stats s=v.values.get(traits.get(i));
                    b[i]=s==null?Double.NaN:s.beta;se[i]=s==null?Double.NaN:s.se;
                    allB &= !Double.isNaN(b[i]);allSe &= !Double.isNaN(se[i]);
                }
                String alleles=".";
                if(withGwas) {
                    double gwBeta=Double.NaN,gwSe=Double.NaN;
                    for(Gwas g:studies.getOrDefault(v.site,List.of())) {
                        boolean missing=g.a1.equals("N") || g.a2.equals("N");
                        boolean rev=g.a1.equals(v.a2) && g.a2.equals(v.a1);
                        if(!missing && !rev && !(g.a1.equals(v.a1) && g.a2.equals(v.a2))) continue;
                        if(Double.isNaN(gwBeta) && !Double.isNaN(g.stats.beta)) {
                            gwBeta=g.stats.beta;alleles=missing?"unknown":rev?"swapped":"direct";
                        }
                        if(Double.isNaN(gwSe)) gwSe=g.stats.se;
                    }
                    b[b.length-1]=gwBeta;se[se.length-1]=gwSe;
                    allB &= !Double.isNaN(gwBeta);allSe &= !Double.isNaN(gwSe);
                }
                if(!align && !withGwas && allB!=allSe)
                    throw new IOException("Original gene-wise beta and SE complete-case axes differ at "+key+"; reconcile the source values");
                if(!allB || !allSe) {incomplete++;audit.printRecord(key,"incomplete",alleles);continue;}
                for(double s:se) if(s<0) throw new IOException("Negative SE for "+key);
                var row=new MatrixRow(key,b,se);
                if(activeGene && !signatures.add(signature(row))) {
                    identical++;audit.printRecord(key,"identical_beta_se_vector",alleles);continue;
                }
                matched.add(row);audit.printRecord(key,"retained",alleles);
                if(alleles.equals("unknown")) unknown++;
                if(alleles.equals("swapped")) swapped++;
            }
        }
        if(matched.isEmpty()) throw new IOException("No variants have complete matched effects and SEs for every trait");
        double minimum=Double.POSITIVE_INFINITY;
        for(MatrixRow r:matched) for(double s:r.ses) if(s>0) minimum=Math.min(minimum,s);
        if(!Double.isFinite(minimum)) throw new IOException("No positive standard error for the R002 zero-SE rule");
        String[] header=new String[traits.size()+1];header[0]="variant";
        for(int j=0;j<traits.size();j++) header[j+1]=traits.get(j);
        long zero=0;
        try(var b=VariantScoreAnalysis.output(out,"betas.tsv",header);var s=VariantScoreAnalysis.output(out,"ses.tsv",header)) {
            for(MatrixRow r:matched) {
                Object[] beta=new Object[header.length],se=new Object[header.length];
                beta[0]=r.variant;se[0]=r.variant;
                for(int j=0;j<r.betas.length;j++) {
                    beta[j+1]=r.betas[j];double value=r.ses[j];
                    if(value==0) {value=minimum;zero++;}
                    se[j+1]=value;
                }
                b.printRecord(beta);s.printRecord(se);
            }
        }
        manifest.put("profile",profile);manifest.put("traits",traits);manifest.put("matched_variants",matched.size());
        manifest.put("selected_rows",panel.selected);manifest.put("first_duplicate_rows_ignored",panel.repeated);
        manifest.put("collapsed_identical_variant_rows",identical);
        manifest.put("incomplete_variants",incomplete);manifest.put("zero_se_replacements",zero);
        manifest.put("minimum_positive_se",minimum);manifest.put("effect_signs_flipped",panel.signedFlips);
        manifest.put("unknown_gwas_alleles_retained",unknown);manifest.put("swapped_gwas_alleles_retained",swapped);
        if(zero>0) warnings.add("R002 replaced "+zero+" zero standard errors by the minimum positive SE of the complete matrix.");
        if(withGwas && (unknown+swapped)>0) warnings.add("R002 retains GWAS effect signs for "+swapped+" swapped and "+unknown+" unknown allele pairs. Use independently aligned statistics for signed or correlation-aware fits.");
        if(panel.variants.size()>matched.size() || panel.repeated>0) warnings.add("Inspect variants.tsv and the manifest for complete-case exclusions, identical gene-wise vectors and first-record duplicate handling.");
    }
}
