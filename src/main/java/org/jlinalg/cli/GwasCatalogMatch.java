/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.GwasCatalogTables.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Match fine-mapped signals, CNV intervals or GxE leads to a declared Catalog release. */
final class GwasCatalogMatch {
    private static final String HELP="""
            catalog-match tpmi --input signals.tsv --mapping traits.tsv --catalog associations.tsv
                --build GRCh38 --release DATE [--ld pairs.tsv] --out NEW
            catalog-match cnv --input intervals.tsv --ancestry ancestry.tsv --catalog associations.tsv
                --build GRCh38 --release DATE [--ancestry-policy exclusive|any] [--ld pairs.tsv] --out NEW
            catalog-match gxe --input leads.tsv --catalog curated.tsv --build GRCh37|GRCh38
                --release LABEL --radius BP --out NEW
            Input columns: id trait chrom start end p. Coordinates are 1-based and inclusive.
            TPMI requires trait term mappings. LD uses id snp r2. R040 requires curated interaction rows.
            Read summary.tsv, skipped.tsv and WARNINGS.md before interpreting missing evidence.
            Exit 3 skips missing inputs. Exit 2 indicates invalid settings or data. Retry in a new directory.
            See docs/literature/catalog-match.md.
            """;
    private final String mode;
    private final boolean tpmi,cnv,gxe;
    private final int radius;
    private final Map<String,RegionIndex> regions=new HashMap<>();
    private final Map<String,Query> queries=new LinkedHashMap<>();
    private final Map<String,Long> reasons=new TreeMap<>();
    private final Set<String> seenTerms=new HashSet<>();
    private Map<String,Set<String>> mappings=Map.of();
    private Set<String> eligible=Set.of();
    private Map<String,Map<String,BigDecimal>> pairs=Map.of();
    private int rows,accepted;
    private long matches;

    private GwasCatalogMatch(String mode,int radius) {
        this.mode=mode; this.radius=radius;
        tpmi=mode.equals("tpmi"); cnv=mode.equals("cnv"); gxe=mode.equals("gxe");
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP); return 0;
        }
        try {
            String mode=args[0];
            var allowed=new HashSet<>(List.of("input","catalog","build","release","out"));
            switch (mode) {
                case "tpmi" -> allowed.addAll(List.of("mapping","ld"));
                case "cnv" -> allowed.addAll(List.of("ancestry","ancestry-policy","ld"));
                case "gxe" -> allowed.add("radius");
                default -> throw new IOException("Select tpmi, cnv or gxe");
            }
            var opts=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),allowed);
            return VariantScoreAnalysis.execute("catalog-match",mode,opts,out,err,(dir,manifest,warnings)->{
                String build=FollowupSupport.required(opts,"build"),release=FollowupSupport.required(opts,"release");
                if (!(build.equals("GRCh38") || mode.equals("gxe") && build.equals("GRCh37")))
                    throw new IOException("Use one assembly throughout. TPMI and CNV profiles require GRCh38");
                int width=mode.equals("gxe") ? Integer.parseInt(FollowupSupport.required(opts,"radius")) : 1_000_000;
                if (width<0) throw new IOException("Provide a nonnegative radius in base pairs");
                manifest.put("assembly",build);
                manifest.put("catalog_release",release);
                manifest.put("radius_bp",width);
                new GwasCatalogMatch(mode,width).execute(opts,dir,manifest,warnings);
            });
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See catalog-match --help.");
            return 2;
        }
    }

    private static final class Query {
        final String id,trait,chrom;
        final int start,end;
        final BigDecimal p;
        final boolean included;
        final Set<String> studies=new HashSet<>(), variants=new HashSet<>();
        long rows, sameTrait;
        int withLd;
        BigDecimal max;
        Query(Table t,boolean cnv) throws IOException {
            id=t.id("id"); trait=t.id("trait"); chrom=chrom(t.field("chrom"));
            start=pos(t.field("start")); end=pos(t.field("end")); p=fraction(t.field("p"));
            if (chrom==null || start<1 || end<start || !cnv && start!=end || p==null)
                throw t.invalid("Check chromosome, positive inclusive coordinates and P for "+id);
            included=cnv ? p.compareTo(CNV)<0 : true;
        }
        int distance(int site) { return Math.max(0,Math.max(start-site,site-end)); }
    }

    /** Binary search by interval start. A prefix maximum preserves nested and very long intervals. */
    private static final class RegionIndex {
        final List<Query> sorted=new ArrayList<>();
        int[] maxEnd;
        void index() {
            sorted.sort(Comparator.comparingInt((Query q)->q.start).thenComparing(q->q.id));
            maxEnd=new int[sorted.size()];
            int max=0;
            for (int i=0;i<maxEnd.length;i++) maxEnd[i]=max=Math.max(max,sorted.get(i).end);
        }
        int last(long bound) {
            int lo=0,hi=sorted.size();
            while (lo<hi) {
                int mid=(lo+hi)>>>1;
                if (sorted.get(mid).start<=bound) lo=mid+1;
                else hi=mid;
            }
            return lo-1;
        }
    }

    private void execute(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings)
            throws IOException {
        var files=new GwasCatalogTables(opts,manifest);
        if (tpmi) mappings=files.mapping();
        if (cnv) {
            String policy=opts.getOrDefault("ancestry-policy","exclusive");
            if (!Set.of("exclusive","any").contains(policy))
                throw new IOException("Select --ancestry-policy exclusive or any");
            eligible=files.eligible(dir,policy.equals("any"));
            manifest.put("ancestry_policy",policy);
            if (policy.equals("any")) warnings.add("Mixed discovery cohorts are eligible. "
                    +"Do not treat these study-level estimates as European-only.");
        }
        try (var t=files.open("input","id","trait","chrom","start","end","p")) {
            while (t.next()) {
                var q=new Query(t,cnv);
                if (queries.putIfAbsent(q.id,q)!=null) throw t.invalid("Duplicate query id "+q.id);
                if (q.included && (!tpmi || mappings.containsKey(q.trait)))
                    regions.computeIfAbsent(q.chrom,k->new RegionIndex()).sorted.add(q);
            }
            if (queries.isEmpty()) throw t.invalid("No query rows");
        }
        regions.values().forEach(RegionIndex::index);
        pairs=files.ld(queries.keySet());
        try (var data=gxe ? files.open("catalog","chrom","pos","trait","test","pubmed","p")
                         : files.open("catalog","CHR_ID","CHR_POS","SNPS","STUDY ACCESSION","P-VALUE",
                                     "DISEASE/TRAIT","MAPPED_TRAIT","MAPPED_TRAIT_URI","CNV");
             var hits=output(dir,"matches.tsv","id","catalog_line","study","snp","chrom","pos","distance_bp",
                     "catalog_p","reported_trait","mapped_trait","matched_term","r2");
             var skip=output(dir,"skipped.tsv","catalog_line","study","reason")) {
            while (data.next()) {
                rows++;
                String study=data.field(gxe ? "pubmed" : "STUDY ACCESSION");
                String reason=match(data,study,hits);
                if (reason==null) accepted++;
                else {
                    reasons.merge(reason,1L,Long::sum);
                    skip.printRecord(data.line,study,reason);
                }
            }
            if (rows==0) throw data.invalid("Empty association table");
        }
        summarize(dir,warnings);
        try (var summary=output(dir,"summary.tsv","profile","queries","catalog_rows","accepted_rows",
                               "excluded_rows","matches","radius_bp","eligible_studies")) {
            summary.printRecord(mode,queries.size(),rows,accepted,rows-accepted,matches,radius,eligible.size());
        }
        manifest.put("catalog_rows",rows);
        manifest.put("match_rows",matches);
        manifest.put("excluded_reasons",reasons);
        if (accepted==0) warnings.add("UNREPORTABLE. No eligible reference rows. Check release, ancestry, "
                +"association fields and filtering thresholds before retrying.");
        if (accepted<rows) warnings.add("Filtered "+(rows-accepted)+" reference rows. Inspect skipped.tsv for "
                +"thresholds, unresolved coordinates, complex associations and ineligible studies.");
        if (gxe) warnings.add("This is a positional screen of curated interaction tests only. "
                +"Confirm build, locus width, trait definitions and exposure. Joint tests are excluded.");
        warnings.add("Absence of a match in supplied records cannot establish novelty. "
                +"Confirm assembly, release, phenotype mapping and LD coverage before interpretation.");
        files.check();
    }

    private String match(Table t,String study,VariantScoreAnalysis.TableWriter hits) throws IOException {
        if (study.isBlank() || !study.equals(study.strip()) || study.equals("NA")) return "NO_STUDY";
        if (gxe && !t.field("test").equals("G×E interaction")) return "NOT_CURATED_INTERACTION";
        if (cnv && !eligible.contains(study)) return "INELIGIBLE_OR_ABSENT_DISCOVERY";
        BigDecimal p=fraction(t.field(gxe ? "p" : "P-VALUE"));
        if (p==null || p.signum()==0) return "INVALID_REFERENCE_P";
        if (cnv ? p.compareTo(SUGGESTIVE)>0 : p.compareTo(GWS)>=0) return "OUTSIDE_P_THRESHOLD";
        String chr=chrom(t.field(gxe ? "chrom" : "CHR_ID"));
        int site=pos(t.field(gxe ? "pos" : "CHR_POS"));
        if (chr==null || site<1) return "NON_SINGLE_POSITION";
        String snp=gxe ? "NA" : t.field("SNPS");
        if (cnv && !t.field("CNV").equals("N")) return "CNV_OR_UNKNOWN";
        if (cnv && !SNP.matcher(snp).matches()) return "NOT_SINGLE_RSID";
        if (tpmi && (snp.isBlank() || snp.equals("NA") || snp.contains(";") || snp.contains(",")
                || snp.contains(" x ") || !snp.equals(snp.strip()))) return "AMBIGUOUS_VARIANT";
        String reported=t.field(gxe ? "trait" : "DISEASE/TRAIT");
        String mapped=gxe ? reported : t.field("MAPPED_TRAIT");
        String[] terms=null;
        if (tpmi) {
            if (mapped.isBlank() || t.field("MAPPED_TRAIT_URI").isBlank()) return "NO_MAPPED_TERM";
            String[] uris=t.field("MAPPED_TRAIT_URI").split(",\\s*",-1);
            terms=uris.length==1 ? new String[]{mapped} : mapped.split(",\\s*",-1);
            if (terms.length!=uris.length) return "AMBIGUOUS_TERM_LIST";
            for (int i=0;i<terms.length;i++)
                if (terms[i].isBlank() || uris[i].isBlank()) return "NO_MAPPED_TERM";
            Collections.addAll(seenTerms,terms);
        }
        var index=regions.get(chr);
        if (index==null) return null;
        for (int j=index.last((long)site+radius);j>=0 && index.maxEnd[j]>=(long)site-radius;j--) {
            Query q=index.sorted.get(j);
            int distance=q.distance(site);
            if (distance>radius) continue;
            String label="NA";
            if (tpmi) {
                var common=new LinkedHashSet<String>();
                for (String term:terms) if (mappings.get(q.trait).contains(term)) common.add(term);
                if (common.isEmpty()) continue;
                label=String.join(" | ",common);
            } else if (gxe && q.trait.equals(reported)) {
                label=reported;
                q.sameTrait++;
            }
            BigDecimal ld=null;
            if (!gxe) {
                ld=pairs.getOrDefault(q.id,Map.of()).get(snp);
                if (q.variants.add(snp) && ld!=null) {
                    q.withLd++;
                    if (q.max==null || ld.compareTo(q.max)>0) q.max=ld;
                }
            }
            hits.printRecord(q.id,t.line,study,snp,chr,site,distance,p,reported,mapped,label,ld==null ? "NA" : ld);
            q.studies.add(study);
            q.rows++; matches++;
        }
        return null;
    }

    private void summarize(Path dir,List<String> warnings) throws IOException {
        int missing=0,partial=0,insufficient=0,filtered=0;
        try (var rowsOut=output(dir,"signals.tsv","id","trait","chrom","start","end","p","status",
                "association_rows","studies","variants","variants_with_ld","max_r2","mapped_terms",
                "terms_in_reference","same_label_rows")) {
            for (var q:queries.values()) {
                var names=mappings.getOrDefault(q.trait,Set.of());
                long present=names.stream().filter(seenTerms::contains).count();
                String state;
                if (!q.included) { state="QUERY_P_OUTSIDE_THRESHOLD"; filtered++; }
                else if (tpmi && names.isEmpty()) { state="NO_TRAIT_MAPPING"; missing++; }
                else if (accepted==0) state="NO_ELIGIBLE_REFERENCE";
                else if (tpmi && present==0) { state="TERM_ABSENT_FROM_REFERENCE"; missing++; }
                else if (q.rows==0) state="NO_MATCH_IN_INPUTS";
                else if (gxe) state="INTERACTION_IN_WINDOW";
                else if (q.max!=null && q.max.compareTo(LD)>=0) state="MATCH_R2_GE_0.1";
                else if (q.withLd!=q.variants.size()) state="MATCH_LD_INCOMPLETE";
                else state="MATCH_ALL_R2_LT_0.1";
                if (!gxe && q.withLd<q.variants.size()) insufficient++;
                if (present>0 && present<names.size()) partial++;
                rowsOut.printRecord(q.id,q.trait,q.chrom,q.start,q.end,q.p,state,q.rows,q.studies.size(),
                        gxe ? "NA" : q.variants.size(),gxe ? "NA" : q.withLd,q.max==null ? "NA" : q.max,
                        tpmi ? names.size() : "NA",tpmi ? present : "NA",gxe ? q.sameTrait : "NA");
            }
        }
        if (missing+partial>0) warnings.add(missing+" queries lack a mapping or have no represented terms. "
                +partial+" have partial coverage. Check the mapping and reference labels verbatim.");
        if (filtered>0) warnings.add("Skipped "+filtered+" CNV queries outside P < 1e-6.");
        if (insufficient>0) warnings.add("LD INCOMPLETE for "+insufficient+" queries. Supply matched cohort r2 "
                +"for every matched variant. The maximum reflects available values only. Missing LD is not zero.");
    }
}
