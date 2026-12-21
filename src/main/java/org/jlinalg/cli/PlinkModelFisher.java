/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.genetics.PlinkFisher;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.ModelFisherInputs.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Native PLINK 1.90b7.1 DOM/REC Fisher analysis and P097 protein missingness scan. */
final class PlinkModelFisher {
    static final String HELP = """
            plink-tools --task model-fisher --bfile PREFIX --out NEW [--missingness FLAGS.tsv]
                [--keep-allele-order true|false] [--max-p NUMBER]
                Native DOM and REC Fisher tests. Default FAM control 1, case 2, missing 0/-9/NA.
                FLAGS overrides FAM with FID IID and PROTEIN|RUN columns. 0 detected, 1 missing.
                Minimum P is unadjusted. Check traits.tsv, results.tsv, leads.tsv and WARNINGS.md.
            plink-tools --task model-fisher --tables COUNTS.tsv --out NEW
                Selected model only. Header id model case_a1 case_a2 control_a1 control_a2.
                SKIP3 means restore data. FAIL2 means check coding, sample IDs and table dimensions.
                See docs/literature/plink-fisher.md.
            """;
    static final Set<String> ALLOWED = Set.of("task","bfile","missingness","keep-allele-order","max-p",
            "tables","out","options-file");
    private static final String[] COUNTS = {"id","model","case_a1","case_a2","control_a1","control_a2"};
    private static final double LEAD_LIMIT = Math.log(5e-12);
    private static final long WINDOW = 10_000_000;
    private record Hit(String protein,String trait,String snp,String chr,long bp,String model,double p,double log) {}
    private record Group(String protein,String chr) {}
    private PlinkModelFisher() {}

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var opts = parsed.options();
        return VariantScoreAnalysis.execute("plink-tools","model-fisher",opts,out,err,(dir,manifest,warnings) -> {
            PlinkToolsCli.validateOptions(opts,ALLOWED);
            if (parsed.recipeSha256()!=null) manifest.put("recipe_sha256",parsed.recipeSha256());
            var pins = new LinkedHashMap<String,Pin>();
            if (opts.containsKey("tables")) {
                if (!Collections.disjoint(opts.keySet(),List.of("bfile","missingness","keep-allele-order","max-p")))
                    throw new IOException("Use --tables alone for selected model counts");
                Pin file = input(opts,"tables");
                pins.put("tables",file);
                tables(file.path(),dir,manifest,warnings);
            } else {
                Path prefix = Path.of(FollowupSupport.required(opts,"bfile")).toAbsolutePath().normalize();
                for (String ext : List.of("bed","bim","fam")) pins.put(ext,Pin.read(Path.of(prefix + "." + ext)));
                boolean keep = switch (opts.getOrDefault("keep-allele-order","false")) {
                    case "true" -> true;
                    case "false" -> false;
                    default -> throw new IOException("Use true or false for --keep-allele-order");
                };
                double maxP = Double.parseDouble(opts.getOrDefault("max-p","1"));
                if (!(maxP > 0 && maxP <= 1)) throw new IOException("Require 0 < --max-p <= 1");
                if (opts.containsKey("missingness")) pins.put("missingness",input(opts,"missingness"));
                try (var bed = PlinkBedDataset.open(prefix,Set.of())) {
                    Path flags = pins.containsKey("missingness") ? pins.get("missingness").path() : null;
                    Design design = read(bed.samples(),pins.get("fam").path(),flags,dir,warnings);
                    scan(bed,pins.get("bim").path(),design,keep,maxP,flags!=null,dir,manifest,warnings);
                }
            }
            var hashes = new LinkedHashMap<String,String>();
            for (var entry : pins.entrySet()) {
                Pin p = entry.getValue();
                p.check();
                if (!FollowupSupport.hash(p.path()).equals(p.sha256())) throw new IOException("Input changed during analysis");
                p.check();
                hashes.put(entry.getKey(),p.sha256());
            }
            manifest.put("input_sha256",hashes);
        });
    }

    private static int cell(String value) throws IOException {
        if (value.isEmpty() || !value.chars().allMatch(c -> c>='0' && c<='9'))
            throw new IOException("Counts must be nonnegative integers");
        return Integer.parseInt(value);
    }

    private static void tables(Path file,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        var ids = new HashSet<String>();
        long underflow = 0, constant = 0;
        var fmt = org.apache.commons.csv.CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true)
                .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
        try (var reader=FollowupSupport.textReader(file); var input=fmt.parse(reader);
             var out=output(dir,"tables.tsv","id","model","case_a1","case_a2","control_a1","control_a2","p","log_p","status")) {
            if (!input.getHeaderNames().equals(List.of(COUNTS))) throw new IOException("Expected " + Arrays.toString(COUNTS));
            for (var row : input) {
                if (!row.isConsistent() || row.get(0).isBlank() || !ids.add(row.get(0))
                        || !Set.of("DOM","REC").contains(row.get(1)))
                    throw new IOException("Check unique id and DOM or REC at row " + row.getRecordNumber());
                int a=cell(row.get(2)), b=cell(row.get(3)), c=cell(row.get(4)), d=cell(row.get(5));
                var r=PlinkFisher.test(a,b,c,d);
                boolean fixed = a+b==0 || c+d==0 || a+c==0 || b+d==0;
                if (fixed) constant++;
                if (r.p()==0) underflow++;
                out.printRecord(row.get(0),row.get(1),a,b,c,d,r.p(),r.logP(),fixed?"FIXED_MARGINS":r.p()==0?"UNDERFLOW":"OK");
            }
        }
        if (ids.isEmpty()) throw new IOException("Empty contingency table file");
        if (constant>0) warnings.add("WARNING. " + constant + " tables have zero margins. Their P value is one by convention.");
        warnUnderflow(underflow,warnings);
        manifest.put("selected_model_tables",ids.size());
    }

    private static void warnUnderflow(long n,List<String> warnings) {
        if (n>0) warnings.add("WARNING. " + n + " probabilities underflowed. Use natural log values for ranking. "
                + "A printed zero is not an exact probability.");
    }

    private static int chromosome(String label) throws IOException {
        String c = label.toUpperCase(Locale.ROOT);
        if (c.startsWith("CHR")) c=c.substring(3);
        int chr = switch(c) {
            case "X" -> 23;
            case "Y" -> 24;
            case "XY" -> 25;
            case "M","MT" -> 26;
            default -> Integer.parseInt(c);
        };
        if (chr<1 || chr>26) throw new IOException("Expected human chromosomes 1-22, X, Y, XY or MT");
        return chr;
    }

    private static void scan(PlinkBedDataset bed,Path bim,Design design,boolean keep,double maxP,boolean proteins,
                             Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        long index=0, tested=0, written=0, haploid=0, x=0, underflow=0, empty=0, swapped=0;
        var hits = new ArrayList<Hit>();
        int words = design.eligible().length;
        long[] aa=new long[words], ab=new long[words], bb=new long[words];
        try (var meta=Files.newBufferedReader(bim);
             var out=output(dir,"results.tsv","trait","chr","snp","bp","a1","a2","case_11","case_12","case_22",
                     "control_11","control_12","control_22","dom_p","rec_p","model","p","log_p","dom_log_p",
                     "rec_log_p","bim_row","a1_swapped","status")) {
            String line;
            while ((line=meta.readLine())!=null) {
                if (line.isBlank()) continue;
                String[] v=line.strip().split("[ \\t]+");
                int chr=chromosome(v[0]);
                long bp=Long.parseLong(v[3]);
                if (bp<1 || bp>Integer.MAX_VALUE) throw new IOException("Expected positive BIM position");
                byte[] bytes=bed.readPackedRow(index++);
                if (chr==24 || chr==26) { haploid++; continue; }
                if (chr==23) x++;
                if (v[4].equalsIgnoreCase(v[5]) || Set.of("0",".").contains(v[4]) || Set.of("0",".").contains(v[5]))
                    throw new IOException("Resolve both distinct alleles at BIM row " + index);
                Arrays.fill(aa,0); Arrays.fill(ab,0); Arrays.fill(bb,0);
                for (int i=0;i<bed.samples().size();i++) {
                    switch ((bytes[i>>>2] >>> ((i&3)*2)) & 3) {
                        case 0 -> set(aa,i);
                        case 2 -> set(ab,i);
                        case 3 -> set(bb,i);
                        default -> { } // BED 01 is a missing genotype in both models.
                    }
                }
                int balance=0, n11=0, n12=0, n22=0;
                for (int i=0;i<words;i++) {
                    long founder=design.founders()[i];
                    balance+=2*(Long.bitCount(aa[i]&founder)-Long.bitCount(bb[i]&founder));
                    if (chr==23) {
                        long males = founder & design.male()[i];
                        balance-=Long.bitCount(aa[i]&males)-Long.bitCount(bb[i]&males);
                    }
                    long valid=design.eligible()[i];
                    if (chr==23) valid &= design.female()[i];
                    n11+=Long.bitCount(aa[i]&=valid);
                    n12+=Long.bitCount(ab[i]&=valid);
                    n22+=Long.bitCount(bb[i]&=valid);
                }
                boolean flip = !keep && balance > 0;
                if (flip) {
                    swapped++;
                    long[] temp=aa; aa=bb; bb=temp;
                    int total=n11; n11=n22; n22=total;
                }
                for (var trait : design.traits()) {
                    int a=0,b=0,c=0;
                    for (int j=0;j<words;j++) {
                        long affected = trait.cases()[j];
                        a+=Long.bitCount(aa[j]&affected);
                        b+=Long.bitCount(ab[j]&affected);
                        c+=Long.bitCount(bb[j]&affected);
                    }
                    int d=n11-a, e=n12-b, f=n22-c;
                    var dom=PlinkFisher.test(a+b,c,d+e,f);
                    var rec=PlinkFisher.test(a,b+c,d,e+f);
                    boolean tie=dom.logP()==rec.logP();
                    String model=tie?"TIE":dom.logP()<rec.logP()?"DOM":"REC";
                    var best=dom.logP()<=rec.logP()?dom:rec;
                    tested++;
                    if (dom.p()==0) underflow++;
                    if (rec.p()==0) underflow++;
                    boolean missingGroup = a+b+c==0 || d+e+f==0;
                    if (missingGroup) empty++;
                    if (proteins && best.logP()<LEAD_LIMIT) {
                        hits.add(new Hit(trait.protein(),trait.name(),v[1],Integer.toString(chr),bp,model,best.p(),best.logP()));
                    }
                    if (best.p()>maxP) continue;
                    written++;
                    out.printRecord(trait.name(),chr,v[1],bp,v[flip?5:4],v[flip?4:5],a,b,c,d,e,f,dom.p(),rec.p(),
                            model,best.p(),best.logP(),dom.logP(),rec.logP(),index,flip,
                            missingGroup?"EMPTY_GROUP":best.p()==0?"UNDERFLOW":"OK");
                }
            }
        }
        if (index!=bed.variantCount()) throw new IOException("BED/BIM inventory changed");
        if (tested==0) throw new VariantScoreAnalysis.Unavailable("No diploid variants. Supply autosomes, X or XY");
        if (haploid>0) warnings.add("WARNING. Excluded " + haploid + " Y and MT variants from both models.");
        if (x>0) warnings.add("WARNING. X tests use females only. Split pseudoautosomal variants to XY before testing.");
        if (empty>0) warnings.add("WARNING. " + empty + " tests have no callable cases or controls. Check EMPTY_GROUP rows.");
        if (written==0) warnings.add("WARNING. No results met --max-p. Check the threshold and trait eligibility.");
        warnUnderflow(underflow,warnings);
        if (proteins) {
            int count=leads(dir,hits);
            manifest.put("window_leads",count);
            manifest.put("significant_pairs",hits.size());
            warnings.add("WARNING. The lower DOM/REC P is unadjusted. Window leads precede LD grouping. "
                    + "Review the panel, allele orientation, population structure and possible assay effects.");
        }
        manifest.put("traits_tested",design.traits().size());
        manifest.put("tests",tested);
        manifest.put("results_written",written);
        manifest.put("skipped_haploid_variants",haploid);
        manifest.put("variants_swapped",swapped);
        manifest.put("keep_allele_order",keep);
        manifest.put("max_p",maxP);
    }

    private static int leads(Path dir,List<Hit> hits) throws IOException {
        // Deterministic greedy selection within a protein across all runs. No LD assumption.
        hits.sort(Comparator.comparingDouble(Hit::log).thenComparing(Hit::trait).thenComparing(Hit::snp));
        Map<Group,NavigableSet<Long>> positions=new HashMap<>();
        int n=0;
        try (var out=output(dir,"leads.tsv","protein","trait","SNP","chr","bp","model","P","log_p")) {
            for (Hit h : hits) {
                var accepted=positions.computeIfAbsent(new Group(h.protein,h.chr),ignore -> new TreeSet<>());
                Long next=accepted.ceiling(h.bp-WINDOW);
                if (next!=null && next<=h.bp+WINDOW) continue;
                accepted.add(h.bp);
                out.printRecord(h.protein,h.trait,h.snp,h.chr,h.bp,h.model,h.p,h.log);
                n++;
            }
        }
        return n;
    }
}
