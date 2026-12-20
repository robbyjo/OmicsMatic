/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** POLYSOLVER table filters. Raw call_stats files cannot establish functional consequences. */
final class PolysolverFilter {
    private PolysolverFilter() {}

    private static final List<String> REQUIRED=List.of("contig","position","judgement",
            "t_ref_count","t_alt_count","n_ref_count","n_alt_count");
    private static final Set<String> EXCLUDED=Set.of("p.A269A","p.T214T","p.T238T");
    private static final Pattern PARTS=Pattern.compile("(\\D+)(\\d+)(\\D+)");
    private record Allele(String individual,String contig) {}

    private static final class Row {
        final long line;
        final String record;
        String decision="PENDING", consequence="NA";
        Allele allele;
        String change;
        long alternate;
        boolean ambiguous;

        Row(long line,String record) {
            this.line=line;
            this.record=record;
        }
    }

    private static String field(String[] fields,int column,long line) throws IOException {
        String value=fields[column];
        if (value.isBlank() || !value.strip().equals(value) || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Missing or malformed field at MuTect line "+line);
        return value;
    }

    private static long number(String[] fields,int column,long line) throws IOException {
        String value=field(fields,column,line);
        if (value.chars().allMatch(c->c>='0' && c<='9')) {
            try { return Long.parseLong(value); }
            catch (NumberFormatException e) { /* Avoid including a private value in diagnostics. */ }
        }
        throw new IOException("Expected a nonnegative count or coordinate at MuTect line "+line);
    }

    private static Map<String,Integer> columns(String header) throws IOException {
        String[] names=header.split("\t",-1);
        var indexes=new HashMap<String,Integer>();
        for (int i=0;i<names.length;i++) {
            if (names[i].isBlank() || indexes.put(names[i],i)!=null)
                throw new IOException("Use distinct, nonempty MuTect column names");
        }
        if (!indexes.keySet().containsAll(REQUIRED)) throw new IOException("Require MuTect columns "+REQUIRED);
        if (indexes.containsKey("individual")!=indexes.containsKey("protein_change"))
            throw new IOException("For annotated input supply both individual and protein_change");
        return indexes;
    }

    private static final class Screen {
        final List<Row> rows=new ArrayList<>(),selected=new ArrayList<>(),ambiguous=new ArrayList<>();
        final Map<Allele,Integer> multiplicity=new HashMap<>();
        final Map<String,Integer> columns;
        final boolean annotated;
        long unusual,unparsed,firstPass;

        Screen(String header) throws IOException {
            columns=columns(header);
            annotated=columns.containsKey("protein_change");
        }

        void accept(String record,long line) throws IOException {
            String[] f=record.split("\t",-1);
            if (f.length!=columns.size()) throw new IOException("Inconsistent column count at MuTect line "+line);
            Row row=new Row(line,record);
            rows.add(row);
            // The original script searches the entire line. Surface discrepancies with the judgement field.
            boolean keep=record.contains("KEEP");
            if (keep!=field(f,columns.get("judgement"),line).equals("KEEP")) unusual++;
            if (!keep) { row.decision="NOT_KEEP"; return; }
            if (record.contains("intron")) { row.decision="INTRON"; return; }
            String contig=field(f,columns.get("contig"),line);
            if (number(f,columns.get("position"),line)==0)
                throw new IOException("Expected a positive position at MuTect line "+line);
            number(f,columns.get("t_ref_count"),line);
            number(f,columns.get("n_ref_count"),line);
            row.alternate=number(f,columns.get("t_alt_count"),line);
            if (number(f,columns.get("n_alt_count"),line)>0) { row.decision="NORMAL_ALT"; return; }
            if (row.alternate<2) { row.decision="LOW_TUMOR_ALT"; return; }
            firstPass++;
            if (!annotated) {
                row.decision="COUNT_SCREEN_ONLY";
                selected.add(row);
                return;
            }
            row.allele=new Allele(field(f,columns.get("individual"),line),contig);
            row.change=field(f,columns.get("protein_change"),line);
            multiplicity.merge(row.allele,1,Integer::sum);
        }

        void resolve() {
            // Only rows surviving the first pass count against an allele. Preserve first encounter
            // order independently for individuals and for their supplied protein changes.
            Map<String,Map<String,List<Row>>> groups=new LinkedHashMap<>();
            for (Row r:rows) if (r.allele!=null) {
                if (multiplicity.get(r.allele)>1) {
                    r.decision="MULTIPLE_PER_ALLELE";
                    continue;
                }
                groups.computeIfAbsent(r.allele.individual(),k->new LinkedHashMap<>())
                        .computeIfAbsent(r.change,k->new ArrayList<>()).add(r);
            }
            for (var byChange:groups.values()) for (var group:byChange.values()) {
                long best=group.stream().mapToLong(r->r.alternate).max().orElseThrow();
                boolean tie=group.stream().filter(r->r.alternate==best).count()>1;
                Row winner=null;
                for (var r:group) {
                    if (tie) {
                        r.ambiguous=true;
                        ambiguous.add(r);
                    }
                    if (r.alternate<best) r.decision="LOWER_SUPPORT";
                    else if (winner!=null) r.decision="TIED_OTHER";
                    else {
                        winner=r;
                        r.decision=tie?"TIED_FIRST":"SELECTED";
                        selected.add(r);
                        r.consequence=split(r.change);
                    }
                }
            }
        }

        String split(String change) {
            if (EXCLUDED.contains(change)) return "EXCLUDED";
            var match=PARTS.matcher(change.substring(Math.min(2,change.length())));
            if (!match.find()) {
                // The source compares two undefined captures as equal.
                unparsed++;
                return "SYNONYMOUS";
            }
            return match.group(1).equals(match.group(3))?"SYNONYMOUS":"NONSYNONYMOUS";
        }
    }

    private static void table(Path dir,String name,String header,List<Row> rows,String category) throws IOException {
        try (var writer=Files.newBufferedWriter(dir.resolve(name+".tsv"))) {
            writer.write(header);
            writer.write('\n');
            for (Row r:rows) if (category==null || category.equals(r.consequence)) {
                writer.write(r.record);
                writer.write('\n');
            }
        }
    }

    static void run(Path input,Path dir,Map<String,Object> meta,List<String> warnings) throws IOException {
        Screen screen=null;
        String header=null;
        try (var reader=FollowupSupport.textReader(input)) {
            long line=0;
            String record;
            while ((record=reader.readLine())!=null) {
                line++;
                if (record.startsWith("#")) continue;
                if (screen==null) {
                    header=record;
                    screen=new Screen(header);
                } else screen.accept(record,line);
            }
        }
        if (screen==null) throw new IOException("Missing MuTect header");
        if (screen.annotated) screen.resolve();
        table(dir,"filtered",header,screen.selected,null);
        table(dir,"ambiguous",header,screen.ambiguous,null);
        var totals=new LinkedHashMap<String,Long>();
        totals.put("input_rows",(long)screen.rows.size());
        totals.put("count_pass",screen.firstPass);
        totals.put("filtered",(long)screen.selected.size());
        totals.put("ambiguous",(long)screen.ambiguous.size());
        totals.put("judgement_disagreements",screen.unusual);
        if (screen.annotated) {
            table(dir,"synonymous",header,screen.selected,"SYNONYMOUS");
            table(dir,"nonsynonymous",header,screen.selected,"NONSYNONYMOUS");
            for (String category:List.of("SYNONYMOUS","NONSYNONYMOUS","EXCLUDED"))
                totals.put(category.toLowerCase(java.util.Locale.ROOT),
                        screen.selected.stream().filter(r->category.equals(r.consequence)).count());
            totals.put("unparsed_changes",screen.unparsed);
        }
        try (var states=output(dir,"decisions.tsv","line","decision","ambiguous","consequence")) {
            for (var r:screen.rows) states.printRecord(r.line,r.decision,r.ambiguous?"yes":"no",r.consequence);
        }
        try (var t=output(dir,"summary.tsv","metric","value")) {
            for (var e:totals.entrySet()) t.printRecord(e.getKey(),e.getValue());
        }
        meta.put("mutect_input",screen.annotated?"annotated":"raw");
        meta.put("mutect_counts",totals);
        if (screen.selected.isEmpty()) warnings.add("NO_RESULT. Review coverage, judgement and decisions.tsv.");
        if (!screen.annotated) warnings.add("COUNT SCREEN ONLY. Raw calls lack supplied consequences. "
                +"Provide an annotated table for allele exclusion, change selection and synonymous filtering.");
        if (screen.unusual>0) warnings.add("The upstream whole-line KEEP check differs from judgement. "
                +"Review the input before using any passing rows.");
        if (!screen.ambiguous.isEmpty()) warnings.add("Tied support. The first maximum remains in filtered.tsv. "
                +"Manually review all competing rows in ambiguous.tsv, including lower counts.");
        if (screen.unparsed>0) warnings.add("Unparsed protein_change labels fell into the upstream synonymous "
                +"group. Verify the supplied labels and review decisions.tsv before use.");
        warnings.add("Research table filtering only. Keep outputs private. No mutation calling, annotation, "
                +"Strelka processing or final P137 mutation classification.");
    }
}
