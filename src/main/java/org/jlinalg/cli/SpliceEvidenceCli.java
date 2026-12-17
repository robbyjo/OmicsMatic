/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R042 and R044. Descriptive evidence review on supplied human cohort annotations. */
final class SpliceEvidenceCli {
    private SpliceEvidenceCli() {}

    private static final String HELP="""
            splice-evidence rare|fine-map|published|pangolin --input scores.tsv[.gz] --out NEW
              rare       R042 independent leads, MAF < 0.01. Supply SNP status, VEP and score columns.
              fine-map   R042 fine-mapped records, PIP > 0.8. Review scores across both strands.
              published  R042 audit existing Table S4 labels, without rescoring.
              pangolin   R044 review splice-loss and rescue evidence per annotated event.
              Supply opaque variant IDs and existing annotations only. Use NA for missing data.
              No prediction or clinical interpretation. SKIP3 missing input. FAIL2 invalid values.
              See docs/literature/splice-evidence.md for exact headers, thresholds and ambiguities.
            """;
    private static final String[] SCORES={
        "acceptor_score_plus","donor_score_plus","acceptor_score_minus","donor_score_minus",
        "acceptor_score_alphagenome_plus","donor_score_alphagenome_plus",
        "acceptor_score_alphagenome_minus","donor_score_alphagenome_minus"
    };
    private static final BigDecimal MAF=new BigDecimal("0.01"), PIP=new BigDecimal("0.8"),
            SCORE=new BigDecimal("0.1"), LOSS=new BigDecimal("0.6"), DELTA=new BigDecimal("0.4");

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op=args[0];
            check(Set.of("rare","fine-map","published","pangolin").contains(op),
                    "Choose rare, fine-map, published or pangolin");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("input","out"));
            return VariantScoreAnalysis.execute("splice-evidence",op,opt,out,err,(dir,manifest,warnings)->{
                Pin pin=input(opt,"input");
                manifest.put("input_sha256",pin.sha256());
                boolean pgr=op.equals("pangolin");
                manifest.put("study",pgr ? "R044" : "R042");
                var counts=new LinkedHashMap<String,Integer>();
                if (pgr) pangolin(pin.path(),dir,counts,warnings);
                else review(op,pin.path(),dir,counts,warnings);
                check(counts.get("rows")>0,"No input rows");
                try (var table=output(dir,"summary.tsv","metric","count")) {
                    for (var e:counts.entrySet()) table.printRecord(e.getKey(),e.getValue());
                }
                pin.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See splice-evidence --help.");
            return 2;
        }
    }

    private static void check(boolean valid,String message) {
        if (!valid) throw new IllegalArgumentException(message);
    }

    private static boolean missing(String s) { return s.equals("NA") || s.equals("."); }

    private static String id(CSVRecord row,String column) throws IOException {
        String s=field(row,column);
        check(!missing(s) && s.equals(s.strip()),"Missing or padded "+column+" at row "+row.getRecordNumber());
        return s;
    }

    private static BigDecimal decimal(CSVRecord row,String key,boolean signed) throws IOException {
        String raw=field(row,key);
        if (missing(raw)) return null;
        try {
            var x=new BigDecimal(raw);
            // Keep decimal comparisons exact without expanding pathological exponents on subtraction.
            if (Math.abs((long)x.scale())>10000) throw new IOException("Extreme decimal scale in "+key);
            if ((signed || x.signum()>=0) && x.abs().compareTo(BigDecimal.ONE)<=0) return x;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected "+key+" in "+(signed ? "[-1,1]" : "[0,1]")+" or NA at row "+row.getRecordNumber());
    }

    private static String show(BigDecimal x) { return x==null ? "NA" : x.toString(); }

    private enum Flag {
        YES, NO, UNKNOWN;
        static Flag of(boolean yes) { return yes ? YES : NO; }
        Flag or(Flag other) {
            if (this==YES || other==YES) return YES;
            return this==NO && other==NO ? NO : UNKNOWN;
        }
        Flag and(Flag other) {
            if (this==NO || other==NO) return NO;
            return this==YES && other==YES ? YES : UNKNOWN;
        }
    }

    private static Flag flag(CSVRecord row,String key) throws IOException {
        return switch (field(row,key).toLowerCase(Locale.ROOT)) {
            case "yes","true","1" -> Flag.YES;
            case "no","false","0" -> Flag.NO;
            case "na","." -> Flag.UNKNOWN;
            default -> throw new IOException("Expected yes, no or NA for "+key+" at row "+row.getRecordNumber());
        };
    }

    private static void count(Map<String,Integer> counts,String key,boolean hit) {
        counts.merge(key,hit ? 1 : 0,Math::addExact);
    }

    private static void pangolin(Path file,Path dir,Map<String,Integer> counts,List<String> warnings)
            throws IOException {
        counts.put("rows",0);
        var events=new HashSet<List<String>>();
        var variants=new HashSet<String>();
        try (var table=open(file,"variant_id","event_id","loss_type","loss_score","nearby_in_frame","gain_score");
             var result=output(dir,"evidence.tsv","variant_id","event_id","loss_type","loss_score","nearby_in_frame",
                     "gain_score","signed_difference","absolute_difference","supplied_delta","low","rescue","excluded")) {
            boolean supplied=table.getHeaderNames().contains("rescue_delta");
            for (var row:table) {
                String variant=id(row,"variant_id"), event=id(row,"event_id"), type=field(row,"loss_type");
                variants.add(variant);
                check(events.add(List.of(variant,event)),"Duplicate event "+variant+" "+event);
                check(Set.of("donor","acceptor","other").contains(type),"Use donor, acceptor or other for loss_type");
                boolean applies=!type.equals("other");
                BigDecimal loss=decimal(row,"loss_score",false), gain=decimal(row,"gain_score",false);
                Flag nearby=flag(row,"nearby_in_frame");
                BigDecimal delta=supplied ? decimal(row,"rescue_delta",true) : null;
                check(delta==null || (applies && nearby==Flag.YES),"Provide rescue_delta only for an eligible gain");
                BigDecimal diff=loss==null || gain==null ? null : loss.subtract(gain);
                BigDecimal abs=diff==null ? null : diff.abs();
                check(delta==null || diff==null || delta.compareTo(diff)==0 || delta.compareTo(abs)==0,
                        "Inconsistent rescue_delta. Supply loss minus gain or its magnitude for "+event);
                Flag low=loss==null ? Flag.UNKNOWN : Flag.of(loss.compareTo(LOSS)<0);
                Flag rescue=Flag.UNKNOWN;
                boolean ambiguous=false;
                if (nearby==Flag.NO) rescue=Flag.NO;
                else if (delta!=null) rescue=Flag.of(delta.compareTo(DELTA)<0);
                else if (nearby==Flag.YES && diff!=null) {
                    boolean signed=diff.compareTo(DELTA)<0, magnitude=abs.compareTo(DELTA)<0;
                    ambiguous=signed!=magnitude;
                    if (!ambiguous) rescue=Flag.of(signed);
                }
                Flag excluded=applies ? low.or(rescue) : Flag.NO;
                count(counts,"rows",true);
                count(counts,"splice_losses",applies);
                count(counts,"low",applies && low==Flag.YES);
                count(counts,"rescue",applies && rescue==Flag.YES);
                count(counts,"both",applies && low==Flag.YES && rescue==Flag.YES);
                count(counts,"ambiguous_delta",applies && ambiguous);
                count(counts,"incomplete_evidence",applies && (low==Flag.UNKNOWN || rescue==Flag.UNKNOWN));
                count(counts,"excluded",excluded==Flag.YES);
                count(counts,"not_excluded",applies && excluded==Flag.NO);
                count(counts,"unresolved",excluded==Flag.UNKNOWN);
                result.printRecord(variant,event,type,show(loss),nearby,show(gain),show(diff),show(abs),show(delta),
                        applies ? low : "NA",applies ? rescue : "NA",applies ? excluded : "NA");
            }
        }
        counts.put("variants",variants.size());
        if (counts.getOrDefault("ambiguous_delta",0)>0)
            warnings.add("Loss minus gain and absolute difference disagree at the cutoff. Check the source convention and supply rescue_delta.");
        if (counts.getOrDefault("incomplete_evidence",0)>0)
            warnings.add("Incomplete loss or rescue evidence. Check scores and nearby in-frame annotations. UNKNOWN is unresolved.");
    }

    private static final class Score {
        private BigDecimal maximum;
        private boolean incomplete, positive;
        private int observed;
        void add(BigDecimal value) {
            if (value==null) incomplete=true;
            else {
                observed++;
                if (value.compareTo(SCORE)>0) positive=true;
                if (maximum==null || value.abs().compareTo(maximum)>0) maximum=value.abs();
            }
        }
        Flag hit() {
            if (maximum!=null && maximum.compareTo(SCORE)>0) return Flag.YES;
            return incomplete ? Flag.UNKNOWN : Flag.NO;
        }
    }

    private static final class Variant {
        final Score spliceAi=new Score(), alpha=new Score();
        int rows;
        BigDecimal criterion;
        Flag snp=Flag.UNKNOWN, missense=Flag.NO, region=Flag.NO, published=Flag.NO;
        boolean partialCriterion;
        void add(CSVRecord row,boolean rare,boolean labels) throws IOException {
            rows++;
            BigDecimal value=decimal(row,rare ? "maf" : "pip",false);
            if (value==null) partialCriterion=true;
            else if (rare) {
                check(value.compareTo(new BigDecimal("0.5"))<=0,"MAF must be a fraction in [0,0.5]");
                check(criterion==null || value.compareTo(criterion)==0,"Conflicting MAF at row "+row.getRecordNumber());
                criterion=value;
            } else if (criterion==null || value.compareTo(criterion)>0) criterion=value;
            if (labels) {
                missense=missense.or(flag(row,"is_missense"));
                published=published.or(flag(row,"is_splice"));
                return;
            }
            if (rare) {
                Flag isSnp=flag(row,"is_snp");
                check(snp==Flag.UNKNOWN || isSnp==Flag.UNKNOWN || isSnp==snp,"Conflicting SNP status at row "+row.getRecordNumber());
                if (isSnp!=Flag.UNKNOWN) snp=isSnp;
            }
            for (String term:field(row,"vep").split("[,&]",-1)) {
                check(!term.isBlank() && term.equals(term.strip()),"Bad VEP term at row "+row.getRecordNumber());
                if (missing(term)) {
                    missense=missense.or(Flag.UNKNOWN);
                    region=region.or(Flag.UNKNOWN);
                } else {
                    missense=missense.or(Flag.of(term.equals("missense_variant")));
                    region=region.or(Flag.of(term.equals("splice_region_variant")));
                }
            }
            for (int i=0;i<SCORES.length;i++) (i<4 ? spliceAi : alpha).add(decimal(row,SCORES[i],true));
        }

        Flag qualified(boolean rare) {
            if (rare) return snp.and(criterion==null ? Flag.UNKNOWN : Flag.of(criterion.compareTo(MAF)<0));
            if (criterion==null) return Flag.UNKNOWN;
            if (criterion.compareTo(PIP)>0) return Flag.YES;
            return partialCriterion ? Flag.UNKNOWN : Flag.NO;
        }
    }

    private static void review(String op,Path file,Path dir,Map<String,Integer> counts,List<String> warnings)
            throws IOException {
        boolean rare=op.equals("rare"), labels=op.equals("published");
        var required=new ArrayList<>(List.of("variant_id",rare ? "maf" : "pip"));
        if (labels) required.addAll(List.of("is_missense","is_splice"));
        else {
            if (rare) required.add("is_snp");
            required.add("vep");
            required.addAll(List.of(SCORES));
        }
        var variants=new LinkedHashMap<String,Variant>();
        counts.put("rows",0);
        try (var table=open(file,required.toArray(String[]::new))) {
            for (var row:table) {
                variants.computeIfAbsent(id(row,"variant_id"),key->new Variant()).add(row,rare,labels);
                count(counts,"rows",true);
            }
        }
        counts.put("variants",variants.size());
        try (var result=output(dir,"evidence.tsv","variant_id","rows",rare ? "maf" : "max_pip","in_range",
                     "is_snp","missense","splice_region","spliceai_max_abs","alphagenome_max_abs",
                     "spliceai_hit","alphagenome_hit","splice","annotation_union","qualifies","selected",
                     "spliceai_observations","alphagenome_observations","positive_only_hit")) {
            for (var entry:variants.entrySet()) {
                var v=entry.getValue();
                Flag qualifies=v.qualified(rare);
                Flag range=rare ? (v.criterion==null ? Flag.UNKNOWN : Flag.of(v.criterion.compareTo(MAF)<0)) : qualifies;
                Flag ai=v.spliceAi.hit(), ag=v.alpha.hit();
                Flag splice=labels ? v.published : ai.or(ag);
                Flag union=v.missense.or(splice);
                if (rare) union=union.or(v.region);
                Flag selected=qualifies.and(union);
                count(counts,"in_range",range==Flag.YES);
                count(counts,"missing_criterion",v.partialCriterion);
                count(counts,"qualifies",qualifies==Flag.YES);
                count(counts,"qualification_unknown",qualifies==Flag.UNKNOWN);
                count(counts,"selected",selected==Flag.YES);
                count(counts,"unresolved",selected==Flag.UNKNOWN);
                count(counts,"not_selected",selected==Flag.NO);
                // Annotation counts refer to variants in the numeric MAF or PIP range,
                // before imposing the additional SNP status requirement on rare leads.
                boolean in=range==Flag.YES;
                count(counts,"missense",in && v.missense==Flag.YES);
                count(counts,"splice",in && splice==Flag.YES);
                count(counts,"both",in && v.missense==Flag.YES && splice==Flag.YES);
                count(counts,"missense_or_splice",in && v.missense.or(splice)==Flag.YES);
                count(counts,"annotation_union",in && union==Flag.YES);
                count(counts,"incomplete_labels",in && (v.missense==Flag.UNKNOWN || splice==Flag.UNKNOWN));
                if (!labels) {
                    count(counts,"incomplete_scores",in && (v.spliceAi.incomplete || v.alpha.incomplete));
                    count(counts,"spliceai",in && ai==Flag.YES);
                    count(counts,"alphagenome",in && ag==Flag.YES);
                    count(counts,"both_predictors",in && ai==Flag.YES && ag==Flag.YES);
                    count(counts,"positive_only_splice",in && (v.spliceAi.positive || v.alpha.positive));
                    if (rare) {
                        count(counts,"unknown_snp",in && v.snp==Flag.UNKNOWN);
                        count(counts,"splice_region",in && v.region==Flag.YES);
                        count(counts,"additional_region_hits",in && v.region==Flag.YES && v.missense.or(splice)!=Flag.YES);
                    }
                }
                Flag direction=Flag.of(v.spliceAi.positive || v.alpha.positive);
                if (direction==Flag.NO && (v.spliceAi.incomplete || v.alpha.incomplete)) direction=Flag.UNKNOWN;
                result.printRecord(entry.getKey(),v.rows,show(v.criterion),range,rare ? v.snp : "NA",
                        v.missense,labels ? "NA" : v.region,show(v.spliceAi.maximum),show(v.alpha.maximum),
                        labels ? "NA" : ai,labels ? "NA" : ag,splice,union,qualifies,selected,
                        labels ? "NA" : v.spliceAi.observed,labels ? "NA" : v.alpha.observed,labels ? "NA" : direction);
            }
        }
        if (labels) warnings.add("Published labels only. No score thresholds were recomputed. NA labels remain unknown.");
        if (counts.getOrDefault("incomplete_scores",0)>0)
            warnings.add("Missing score channels. A recorded hit still counts. Check both strands before interpreting an unresolved absence.");
        if (counts.getOrDefault("unknown_snp",0)>0)
            warnings.add("SNP status unavailable for some low-frequency leads. Annotation counts precede this filter. Supply is_snp for final eligibility.");
        if (counts.getOrDefault("unresolved",0)>0 || counts.getOrDefault("missing_criterion",0)>0)
            warnings.add("Check unresolved decisions and missing fields in evidence.tsv. Unknown annotations and thresholds were not imputed.");
    }
}
