/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVFormat;

/** The processed-column branch of ukbnmr 2.2 compute_extended_ratios. */
final class UkbnmrNative {
    // R fwrite quotes headers and text fields, including identifiers containing tabs.
    private static final CSVFormat TSV=CSVFormat.TDF.builder()
            .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();
    static final Set<String> OPTIONS=Set.of("input","out");
    static final String HELP="""
            ukbnmr ratios --input PROCESSED.tsv[.gz] --out NEW
              Supply observations in rows and exact ukbnmr 2.2 short biomarker names in columns.
              At least one recognized biomarker is required. Other identifiers and fields pass through.
              Computes the 76 extended ratios with existing precursors. When no standard Nightingale
              ratio column is present, also evaluates the original 81 standard ratios.
              ratios.tsv preserves input order and follows original column replacement/removal.
              formulae.tsv gives target, operands, scale and availability for all 157 formulas.
            """;
    private static final List<String> SUBCLASSES=List.of("XXL_VLDL","XL_VLDL","L_VLDL","M_VLDL","S_VLDL","XS_VLDL",
            "L_LDL","M_LDL","S_LDL","IDL","XL_HDL","L_HDL","M_HDL","S_HDL");
    private static final List<String> CLASSES=List.of("VLDL","LDL","HDL");
    private static final List<String> LIPIDS=List.of("CE","FC","C","PL","TG");
    private static final Pattern NUMBER=Pattern.compile("[+-]?(?:(?:[0-9]+(?:\\.[0-9]*)?)|(?:\\.[0-9]+))(?:[Ee][+-]?[0-9]+)?");

    private UkbnmrNative() { }
    record Formula(String target,String numerator,String denominator,boolean percent) { }

    private static void composition(List<Formula> list,String prefix) {
        for (String lipid:LIPIDS) {
            String part=prefix+"_"+lipid;
            list.add(new Formula(part+"_pct",part,prefix+"_L",true));
        }
    }

    private static void cholesterol(List<Formula> list,List<String> classes) {
        for (String lipid:List.of("FC","CE")) {
            for (String prefix:classes) {
                String part=prefix+"_"+lipid;
                list.add(new Formula(part+"_pct_C",part,prefix+"_C",true));
            }
        }
        for (String prefix:classes) {
            list.add(new Formula(prefix+"_FC_by_CE",prefix+"_FC",prefix+"_CE",false));
        }
    }

    static List<Formula> standard() {
        var list=new ArrayList<Formula>(81);
        for (String prefix:SUBCLASSES) composition(list,prefix);
        for (String fa:List.of("Omega_3","Omega_6","LA","MUFA","PUFA","SFA","DHA"))
            list.add(new Formula(fa+"_pct",fa,"Total_FA",true));
        list.add(new Formula("Omega_6_by_Omega_3","Omega_6","Omega_3",false));
        list.add(new Formula("ApoB_by_ApoA1","ApoB","ApoA1",false));
        list.add(new Formula("PUFA_by_MUFA","PUFA","MUFA",false));
        list.add(new Formula("TG_by_PG","Total_TG","Phosphoglyc",false));
        return List.copyOf(list);
    }

    static List<Formula> extended() {
        var list=new ArrayList<Formula>(76);
        cholesterol(list,SUBCLASSES);
        for (String prefix:CLASSES) composition(list,prefix);
        cholesterol(list,CLASSES);
        composition(list,"Total");
        cholesterol(list,List.of("Total"));
        list.add(new Formula("Omega_3_pct_PUFA","Omega_3","PUFA",true));
        list.add(new Formula("Omega_6_pct_PUFA","Omega_6","PUFA",true));
        return List.copyOf(list);
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP); return 0;
        }
        try {
            var options=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("ukbnmr","ratios",options,out,err,
                    (dir,manifest,warnings)->compute(options,dir,manifest));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See ukbnmr ratios --help."); return 2;
        }
    }

    private record Step(Formula formula,int numerator,int denominator,int output) { }
    private static final class Plan {
        final Map<String,Integer> slots=new LinkedHashMap<>();
        final Set<String> output=new LinkedHashSet<>();
        final List<Step> steps=new ArrayList<>();

        Plan(String[] headers) throws IOException {
            for (String name:headers) {
                if (name.isBlank() || slots.containsKey(name)) throw new IOException("Require distinct, nonblank TSV column names");
                slots.put(name,slots.size()); output.add(name);
            }
            if (output.stream().noneMatch(UkbnmrExtract.names()::contains))
                throw new IOException("No canonical ukbnmr 2.2 biomarker fields. Extract processed biomarker names first");
        }
        void prepare(List<Formula> formulas,String group,boolean enabled,VariantScoreAnalysis.TableWriter writer) throws IOException {
            for (var f:formulas) {
                String action;
                if (!enabled) action=output.contains(f.target) ? "PRESERVED_STANDARD" : "SKIPPED_STANDARD_GROUP";
                else if (output.contains(f.numerator) && output.contains(f.denominator)) {
                    int target=slots.computeIfAbsent(f.target,k->slots.size());
                    action=output.add(f.target) ? "ADDED" : "RECOMPUTED";
                    steps.add(new Step(f,slots.get(f.numerator),slots.get(f.denominator),target));
                } else action=output.remove(f.target) ? "REMOVED" : "UNAVAILABLE";
                writer.printRecord(group,f.target,f.numerator,f.denominator,f.percent?100:1,action);
            }
        }
    }

    private static void compute(Map<String,String> opts,Path dir,Map<String,Object> manifest) throws IOException {
        Path input=Path.of(FollowupSupport.required(opts,"input"));
        String checksum=FollowupSupport.hash(input);
        try (var reader=IntogenTables.reader(input);
             var parser=TSV.parse(reader);
             var formulas=VariantScoreAnalysis.output(dir,"formulae.tsv","group","target","numerator","denominator","scale","action")) {
            var records=parser.iterator();
            if (!records.hasNext()) throw new IOException("Missing TSV header");
            String[] names=records.next().toList().toArray(String[]::new);
            var plan=new Plan(names);
            var standards=standard();
            boolean hasStandard=standards.stream().anyMatch(f->plan.output.contains(f.target));
            plan.prepare(standards,"NIGHTINGALE",!hasStandard,formulas);
            plan.prepare(extended(),"EXTENDED",true,formulas);
            String[] kept=plan.output.toArray(String[]::new);
            int[] sourceIndex=Arrays.stream(kept).mapToInt(plan.slots::get).toArray();
            long rows=0;
            // Dropping the last column yields a 0-by-0 data.table in R.
            if (kept.length==0) Files.createFile(dir.resolve("ratios.tsv"));
            try (var result=kept.length==0 ? null : VariantScoreAnalysis.output(dir,"ratios.tsv",kept)) {
                while (records.hasNext()) {
                    rows++;
                    var row=records.next();
                    if (row.size()!=names.length) throw new IOException("Incorrect TSV width at data row "+rows);
                    String[] values=new String[plan.slots.size()];
                    for (int i=0;i<row.size();i++) values[i]=row.get(i);
                    for (Step step:plan.steps) {
                        Double a=number(values[step.numerator],step.formula.numerator,rows);
                        Double b=number(values[step.denominator],step.formula.denominator,rows);
                        values[step.output]=ratio(a,b,step.formula.percent);
                    }
                    String[] output=new String[kept.length];
                    for (int i=0;i<output.length;i++) output[i]=values[sourceIndex[i]];
                    if (result!=null) result.printRecord((Object[])output);
                }
            }
            manifest.put("original_package","ukbnmr 2.2");
            manifest.put("source_function","compute_extended_ratios (processed columns)");
            manifest.put("input_rows",rows);
            manifest.put("output_rows",kept.length==0 ? 0 : rows);
            manifest.put("standard_ratio_present_on_input",hasStandard);
            manifest.put("calculated_columns",plan.steps.size());
            manifest.put("output_columns",kept.length);
        }
        if (!checksum.equals(FollowupSupport.hash(input))) throw new IOException("Input table changed during processing");
        manifest.put("input_sha256",checksum);
    }

    private static Double number(String raw,String name,long row) throws IOException {
        String v=raw.strip();
        return switch (v) {
            case "", "NA" -> null;
            case "NaN" -> Double.NaN;
            case "Inf","+Inf","Infinity","+Infinity" -> Double.POSITIVE_INFINITY;
            case "-Inf","-Infinity" -> Double.NEGATIVE_INFINITY;
            default -> {
                if (!NUMBER.matcher(v).matches())
                    throw new IOException("Nonnumeric "+name+" at data row "+row);
                yield Double.parseDouble(v);
            }
        };
    }
    private static String ratio(Double a,Double b,boolean percent) {
        // R 4.3.2 propagates the left operand's missing-payload when both are NA/NaN.
        if (a==null) return "NA";
        if (Double.isNaN(a)) return "NaN";
        if (b==null) return "NA";
        double value=a/b;
        if (percent) value*=100;
        if (value==Double.POSITIVE_INFINITY) return "Inf";
        if (value==Double.NEGATIVE_INFINITY) return "-Inf";
        return Double.toString(value);
    }
}
