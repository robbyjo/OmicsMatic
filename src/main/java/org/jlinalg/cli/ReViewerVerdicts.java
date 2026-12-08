/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.EnumMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.TreeMap;
import java.util.regex.Pattern;

/** Concordance measures used in the REViewer manual review study (Dolzhenko et al., 2022). */
final class ReViewerVerdicts {
    private ReViewerVerdicts() {}

    private enum Verdict {
        NORMAL("normal"), INTERMEDIATE("intermediate"), FULL("full-expansion"), DOUBLE("double-expansion");

        final String name;
        Verdict(String name) { this.name = name; }

        static Verdict parse(String cell, long line, String field) throws IOException {
            String text = cell.strip().toLowerCase(Locale.ROOT);
            for (Verdict v : values()) if (v.name.equals(text)) return v;
            throw new IOException("Line " + line + ", " + field + " has an unknown or missing verdict. "
                    + "Use normal, intermediate, full-expansion or double-expansion for every call.");
        }

        boolean expanded() { return this != NORMAL; }
    }

    private static final class Counts {
        long rows, discordant, unanimous, threeOrMore, ties;
        long ehFull, ehFigure, ehBinary, figureUnanimousAgree, figureUnanimousDisagree;

        void add(long dissent, boolean tied, boolean fullAgreement, boolean figureAgreement, boolean binaryAgreement) {
            rows++;
            discordant += dissent;
            if (dissent == 0) {
                unanimous++;
                if (figureAgreement) figureUnanimousAgree++;
                else figureUnanimousDisagree++;
            }
            if (dissent >= 3) threeOrMore++;
            if (tied) ties++;
            if (fullAgreement) ehFull++;
            if (figureAgreement) ehFigure++;
            if (binaryAgreement) ehBinary++;
        }
    }

    private static final Pattern ANALYST = Pattern.compile("Analyst ?([1-9][0-9]*)");

    static void run(Map<String,String> options, Path work, Map<String,Object> metadata,
                    List<String> warnings) throws Exception {
        Path input = ExpansionHunterCli.input(options, "input", metadata);
        var total = new Counts();
        var loci = new LinkedHashMap<String,Counts>();
        try (var reader = FollowupSupport.textReader(input);
             var rows = VariantScoreAnalysis.output(work, "genotypes.tsv", "sample","locus","pcr_verdict",
                     "eh_verdict","consensus","tied","modal_votes","discordant_votes","eh_four_class_agreement",
                     "eh_figure4d_agreement","eh_binary_agreement");
             var reviewers = VariantScoreAnalysis.output(work, "analysts.tsv", "analyst","genotypes",
                     "four_class_pcr_agreement","figure4d_pcr_agreement","binary_pcr_agreement");
             var locusTable = VariantScoreAnalysis.output(work, "loci.tsv", "locus","genotypes","discordant_votes",
                     "mean_discordant_votes","unanimous","three_or_more_discordant","ties","eh_four_class_pcr_agreement",
                     "eh_figure4d_pcr_agreement","eh_binary_pcr_agreement");
             var summary = VariantScoreAnalysis.output(work, "summary.tsv", "genotypes","analysts","analyst_verdicts",
                     "unanimous","three_or_more_discordant","ties","eh_four_class_pcr_agreement","eh_figure4d_pcr_agreement",
                     "eh_figure4d_pcr_disagreement","figure4d_agree_unanimous","figure4d_disagree_unanimous",
                     "eh_binary_pcr_agreement","analyst_mean_binary_pcr_agreement")) {
            String line = reader.readLine();
            if (line == null) throw new IOException("Empty input. Supply a tab-delimited REViewer verdict table.");
            String[] header = line.split("\t", -1);
            var positions = new LinkedHashMap<String,Integer>();
            var analyst = new TreeMap<Integer,Integer>();
            for (int i=0; i<header.length; i++) {
                String column = header[i].strip();
                if (positions.put(column,i) != null) throw new IOException("Duplicate table header: " + column);
                var m = ANALYST.matcher(column);
                if (m.matches() && analyst.put(Integer.parseInt(m.group(1)),i) != null)
                    throw new IOException("Duplicate analyst number: " + column);
            }
            for (String required : List.of("Sample","Locus","PCR_verdict","EH_verdict"))
                if (!positions.containsKey(required)) throw new IOException("Input needs column " + required);
            if (analyst.isEmpty() || analyst.lastKey()!=analyst.size())
                throw new IOException("Provide consecutive Analyst1 through AnalystN columns with recorded verdicts.");
            long[] full = new long[analyst.size()], figure = new long[analyst.size()], binary = new long[analyst.size()];
            long lineNumber=1;
            while ((line=reader.readLine())!=null) {
                lineNumber++;
                if (line.isBlank()) continue;
                String[] c=line.split("\t",-1);
                if (c.length!=header.length) throw new IOException("Unexpected field count on line " + lineNumber);
                String sample=c[positions.get("Sample")].strip(), locus=c[positions.get("Locus")].strip();
                if (sample.isEmpty() || locus.isEmpty()) throw new IOException("Missing Sample or Locus on line " + lineNumber);
                Verdict truth=Verdict.parse(c[positions.get("PCR_verdict")],lineNumber,"PCR_verdict");
                Verdict eh=Verdict.parse(c[positions.get("EH_verdict")],lineNumber,"EH_verdict");
                String gene=locus.split("[\\s(]",2)[0];
                boolean binaryLocus=gene.equalsIgnoreCase("FMR1") || gene.equalsIgnoreCase("C9orf72");
                var votes=new EnumMap<Verdict,Integer>(Verdict.class);
                for (var item : analyst.entrySet()) {
                    int i=item.getKey()-1;
                    Verdict v=Verdict.parse(c[item.getValue()],lineNumber,header[item.getValue()]);
                    votes.merge(v,1,Integer::sum);
                    if (v==truth) full[i]++;
                    if (v.expanded()==truth.expanded()) binary[i]++;
                    if (binaryLocus ? v.expanded()==truth.expanded() : v==truth) figure[i]++;
                }
                int max=votes.values().stream().mapToInt(Integer::intValue).max().orElseThrow();
                var modes=new ArrayList<String>();
                votes.forEach((v,n)->{ if (n==max) modes.add(v.name); });
                int dissent=analyst.size()-max;
                boolean tied=modes.size()>1, match=eh==truth, binaryMatch=eh.expanded()==truth.expanded();
                boolean figureMatch=binaryLocus ? binaryMatch : match;
                total.add(dissent,tied,match,figureMatch,binaryMatch);
                loci.computeIfAbsent(locus,k->new Counts()).add(dissent,tied,match,figureMatch,binaryMatch);
                rows.printRecord(sample,locus,truth.name,eh.name,String.join(",",modes),tied,max,dissent,match,figureMatch,binaryMatch);
            }
            if (total.rows==0) throw new IOException("The input table contains no genotype verdict rows.");
            long binarySummed=0;
            for (var item:analyst.entrySet()) {
                int i=item.getKey()-1;
                reviewers.printRecord(header[item.getValue()],total.rows,full[i],figure[i],binary[i]);
                binarySummed+=binary[i];
            }
            for (var e:loci.entrySet()) {
                Counts c=e.getValue();
                locusTable.printRecord(e.getKey(),c.rows,c.discordant,(double)c.discordant/c.rows,c.unanimous,
                        c.threeOrMore,c.ties,c.ehFull,c.ehFigure,c.ehBinary);
            }
            summary.printRecord(total.rows,analyst.size(),total.rows*analyst.size(),total.unanimous,total.threeOrMore,
                    total.ties,total.ehFull,total.ehFigure,total.rows-total.ehFigure,total.figureUnanimousAgree,
                    total.figureUnanimousDisagree,total.ehBinary,(double)binarySummed/analyst.size());
            metadata.put("genotypes",total.rows);
            metadata.put("reviewers",analyst.size());
            if (total.ties>0) warnings.add(total.ties+" genotypes had tied modal verdicts. Inspect all tied labels in genotypes.tsv.");
        }
    }
}
