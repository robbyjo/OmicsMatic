/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.StringJoiner;
import java.util.TreeMap;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.field;
import static org.jlinalg.cli.AnalysisFileSupport.open;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P137, Methods, LOH in HLA. The two evidence sources precede manual adjudication. */
final class HlaCopyReview {
    private HlaCopyReview() {}

    private static final String CN1="HLA_type1copyNum_withBAFBin", CN2="HLA_type2copyNum_withBAFBin";
    private static final String MINOR="sequenza_minor", NA="NA";
    private static final String[] INPUT={
            "region","HLA_A_type1","HLA_A_type2","LossAllele","KeptAllele","numMisMatchSitesCov",
            CN1,CN1+"_upper",CN2,CN2+"_upper","PVal_unique"};
    private static final String[] OUTPUT={
            "region","HLA_A_type1","HLA_A_type2","LossAllele","KeptAllele","PVal_unique","numMisMatchSitesCov",
            "lost_copy","lost_upper","kept_copy",MINOR,"imbalance","lost_copy_ok","lost_upper_ok","kept_copy_ok",
            "sites_ok","lohhla_candidate","sequenza_candidate","comparison","missing_fields"};
    private static final Pattern DECIMAL=Pattern.compile(
            "[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]{1,3})?");
    private static final Pattern INTEGER=Pattern.compile("[0-9]+");

    private record Pair(String region,String low,String high) {}

    private static IOException invalid(CSVRecord row,String message) {
        return new IOException("Review row "+row.getRecordNumber()+". "+message);
    }

    private static String label(CSVRecord row,String name,boolean optional) throws IOException {
        String value=field(row,name);
        if ((!optional && NA.equals(value)) || value.chars().anyMatch(Character::isISOControl))
            throw invalid(row,"Check "+name);
        return value;
    }

    private static BigDecimal number(CSVRecord row,String name,boolean integer) throws IOException {
        String value=field(row,name);
        if (value.equals(NA)) return null;
        if (value.length()>80 || !(integer ? INTEGER : DECIMAL).matcher(value).matches())
            throw invalid(row,"Expected "+(integer?"a nonnegative integer":"a decimal")+" or NA for "+name);
        return new BigDecimal(value);
    }

    private static String value(BigDecimal n) { return n==null ? NA : n.toString(); }

    private static String check(BigDecimal n,String limit,boolean less) {
        if (n==null) return NA;
        int order=n.compareTo(new BigDecimal(limit));
        return (less ? order<0 : order>0) ? "yes" : "no";
    }

    private static String compare(String lohhla,String sequenza) {
        if (NA.equals(lohhla) || NA.equals(sequenza)) return "INCOMPLETE";
        if ("yes".equals(lohhla)) return "yes".equals(sequenza) ? "BOTH" : "LOHHLA_ONLY";
        return "yes".equals(sequenza) ? "SEQUENZA_ONLY" : "NEITHER";
    }

    static void run(Path input,Path dir,Map<String,Object> meta,List<String> warnings) throws IOException {
        var seen=new HashSet<Pair>();
        var counts=new TreeMap<String,Long>();
        long unknown=0,missingMinor=0,negative=0;
        try (var rows=open(input,INPUT); var table=output(dir,"review.tsv",OUTPUT)) {
            boolean hasMinor=rows.getHeaderNames().contains(MINOR);
            for (CSVRecord row:rows) {
                String region=label(row,"region",false);
                String a=label(row,"HLA_A_type1",false),b=label(row,"HLA_A_type2",false);
                if (a.equals(b)) throw invalid(row,"Two distinct allele identifiers are required");
                Pair pair=a.compareTo(b)<0 ? new Pair(region,a,b) : new Pair(region,b,a);
                if (!seen.add(pair)) throw invalid(row,"Duplicate region and allele pair");
                String loss=label(row,"LossAllele",true),kept=label(row,"KeptAllele",true);
                if ((!NA.equals(loss) && !a.equals(loss) && !b.equals(loss))
                        || (!NA.equals(kept) && !a.equals(kept) && !b.equals(kept))
                        || (!NA.equals(loss) && loss.equals(kept)))
                    throw invalid(row,"Check LossAllele and KeptAllele against the two allele identifiers");

                BigDecimal p=number(row,"PVal_unique",false),sites=number(row,"numMisMatchSitesCov",true);
                if (p!=null && (p.signum()<0 || p.compareTo(BigDecimal.ONE)>0))
                    throw invalid(row,"PVal_unique must be in [0,1] or NA");
                BigDecimal minor=hasMinor ? number(row,MINOR,true) : null;
                BigDecimal first=number(row,CN1,false),second=number(row,CN2,false);
                BigDecimal upper1=number(row,CN1+"_upper",false),upper2=number(row,CN2+"_upper",false);
                if ((first!=null && first.signum()<0) || (second!=null && second.signum()<0)) negative++;
                // Roles come from coverage, not the order of the two copy estimates.
                BigDecimal lostCopy=NA.equals(loss) ? null : a.equals(loss) ? first : second;
                BigDecimal lostUpper=NA.equals(loss) ? null : a.equals(loss) ? upper1 : upper2;
                BigDecimal keptCopy=NA.equals(kept) ? null : a.equals(kept) ? first : second;

                var missing=new StringJoiner(";");
                if (p==null) missing.add("PVal_unique");
                if (sites==null) missing.add("numMisMatchSitesCov");
                if (NA.equals(loss)) missing.add("LossAllele");
                else {
                    if (lostCopy==null) missing.add("lost_copy");
                    if (lostUpper==null) missing.add("lost_upper");
                }
                if (NA.equals(kept)) missing.add("KeptAllele");
                else if (keptCopy==null) missing.add("kept_copy");

                String imbalance=check(p,"0.01",true),copyOk=check(lostCopy,"0.5",true);
                String upperOk=check(lostUpper,"0.7",true),keptOk=check(keptCopy,"0.75",false);
                String sitesOk=check(sites,"10",false);
                String lohhla;
                if (missing.length()>0) {
                    unknown++;
                    lohhla=NA;
                } else {
                    lohhla=List.of(imbalance,copyOk,upperOk,keptOk,sitesOk).contains("no") ? "no" : "yes";
                }
                if (minor==null) {
                    missing.add(MINOR);
                    missingMinor++;
                }
                String sequenza=minor==null ? NA : minor.signum()==0 ? "yes" : "no";
                String comparison=compare(lohhla,sequenza);
                counts.merge(comparison,1L,Long::sum);
                table.printRecord(region,a,b,loss,kept,value(p),value(sites),value(lostCopy),value(lostUpper),
                        value(keptCopy),value(minor),imbalance,copyOk,upperOk,keptOk,sitesOk,lohhla,sequenza,
                        comparison,missing.length()==0 ? "." : missing.toString());
            }
        } catch (UncheckedIOException ex) {
            throw new IOException("Check TSV quoting and row structure in the review input",ex);
        }

        long discordant=counts.getOrDefault("LOHHLA_ONLY",0L)+counts.getOrDefault("SEQUENZA_ONLY",0L);
        counts.put("rows",(long)seen.size());
        counts.put("missing_lohhla",unknown);
        counts.put("missing_sequenza",missingMinor);
        counts.put("negative_copy_rows",negative);
        meta.put("p137_review",counts);
        if (seen.isEmpty() || (unknown==seen.size() && missingMinor==seen.size()))
            warnings.add("NO_RESULT. No evaluable candidate flags. Check the input and missing_fields.");
        if (unknown>0)
            warnings.add(unknown+" incomplete LOHHLA rows. Restore the missing measurements or role labels.");
        if (missingMinor>0)
            warnings.add(missingMinor+" rows lack sequenza_minor. Supply matching locus and specimen copy calls.");
        if (negative>0)
            warnings.add(negative+" rows retain negative raw copy estimates. Review coverage, purity and ploidy.");
        if (discordant>0)
            warnings.add(discordant+" discordant rows require manual review of coverage, purity and regional evidence.");
        warnings.add("P137 research candidates only. Review missing_fields and both independent flags in review.tsv. "
                +"No final loss classification or clinical interpretation.");
    }
}
