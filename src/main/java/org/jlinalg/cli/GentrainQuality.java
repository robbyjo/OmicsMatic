/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

/** Inclusive filters on previously estimated locus and sample quality metrics. */
final class GentrainQuality {
    private GentrainQuality() {}
    static final Set<String> OPTIONS = Set.of("markers","samples","out","min-score","min-call-rate",
            "call-rate-unit","marker-id-column","score-column","sample-id-column","call-rate-column");
    static final String HELP = """
            gentrain qc --markers SNP_TABLE [--samples SAMPLE_TABLE] --out NEW
              Either table can be supplied on its own. Both accept UTF-8 TSV or CSV, optionally gzipped.
              --min-score 0.7 and --min-call-rate 0.95 are inclusive. Thresholds use fractions.
              --call-rate-unit fraction|percent applies to bare sample values. A % suffix is explicit.
              Override headings with --marker-id-column, --score-column, --sample-id-column or --call-rate-column.
              Outputs include markers.tsv or samples.tsv and retained / excluded ID lists.
            """;
    private record Fields(String table,String id,String metric,String cutoffOption,String defaultCutoff,
                          String idOption,String metricOption,List<String> idAliases,List<String> metricAliases) {}
    private static final Fields MARKER=new Fields("markers","marker","gentrain_score","min-score","0.7",
            "marker-id-column","score-column",List.of("marker","SNP Name","Name"),List.of("GenTrain Score"));
    private static final Fields SAMPLE=new Fields("samples","sample","call_rate","min-call-rate","0.95",
            "sample-id-column","call-rate-column",List.of("sample","Sample ID","Sample Name"),List.of("Call Rate"));
    private static final Set<String> MISSING=Set.of("",".","NA","N/A","NAN","NULL");
    private record Score(BigDecimal value) {}

    static void run(Map<String,String> options,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        if (!options.containsKey("markers") && !options.containsKey("samples"))
            throw new IOException("Supply at least one of --markers or --samples");
        String units=options.getOrDefault("call-rate-unit","fraction");
        if (!units.equals("percent") && !units.equals("fraction"))
            throw new IOException("Choose --call-rate-unit fraction or percent");
        for (Fields f:List.of(MARKER,SAMPLE)) {
            if (options.containsKey(f.table)) filter(f,options,units,dir,manifest,warnings);
            else if (options.containsKey(f.idOption) || options.containsKey(f.metricOption)
                    || options.containsKey(f.cutoffOption) || f==SAMPLE && options.containsKey("call-rate-unit"))
                throw new IOException("Supply --"+f.table+" when setting its columns, units or threshold");
        }
    }
    private static void filter(Fields f,Map<String,String> opts,String units,Path dir,
                               Map<String,Object> manifest,List<String> warnings) throws IOException {
        BigDecimal cutoff=number(opts.getOrDefault(f.cutoffOption,f.defaultCutoff),false,"--"+f.cutoffOption);
        Path path=Path.of(FollowupSupport.required(opts,f.table));
        Map<String,Score> values=new LinkedHashMap<>();
        long repeated=0;
        String idName,scoreName;
        try (var reader=GwasE2gTsv.open(path)) {
            var schema=GenomeStudioInputs.header(reader,path);
            var names=schema.names();
            idName=column(names,opts.get(f.idOption),f.idAliases,f.idOption);
            scoreName=column(names,opts.get(f.metricOption),f.metricAliases,f.metricOption);
            if (idName.equals(scoreName)) throw new IOException("Choose distinct ID and score columns");
            checkMetric(f,scoreName);
            int idIndex=names.get(idName),scoreIndex=names.get(scoreName);
            try (var parser=schema.format().parse(reader)) {
                for (var row:parser) {
                    if (row.size()!=names.size()) throw new IOException(path+" data row "+row.getRecordNumber()+" has the wrong number of fields");
                    String id=row.get(idIndex);
                    if (id.isBlank() || !id.equals(id.strip()) || id.chars().anyMatch(Character::isISOControl))
                        throw new IOException("Blank, padded or control-character "+f.id+" ID at row "+row.getRecordNumber());
                    String raw=row.get(scoreIndex).strip();
                    boolean percent=f==SAMPLE && (raw.endsWith("%") || units.equals("percent"));
                    boolean missing=MISSING.contains(raw.toUpperCase(Locale.ROOT));
                    if (f==SAMPLE && raw.endsWith("%")) raw=raw.substring(0,raw.length()-1).strip();
                    var score=new Score(missing?null:number(raw,percent,id+" ("+scoreName+")"));
                    Score prior=values.putIfAbsent(id,score);
                    if (prior!=null) {
                        if (!prior.equals(score)) throw new IOException("Conflicting "+scoreName+" for "+id+
                                ". Check for mixed arrays or cluster-training batches and run each separately");
                        repeated++;
                    }
                }
            }
        }
        int retained=0,missing=0;
        try (var table=VariantScoreAnalysis.output(dir,f.table+".tsv",f.id,f.metric,"status");
             var pass=Files.newBufferedWriter(dir.resolve("retained-"+f.table+".txt"));
             var fail=Files.newBufferedWriter(dir.resolve("excluded-"+f.table+".txt"))) {
            for (var entry:values.entrySet()) {
                BigDecimal value=entry.getValue().value();
                boolean eligible=value!=null && value.compareTo(cutoff)>=0;
                String status=value==null?"missing":eligible?"retained":"below-threshold";
                table.printRecord(entry.getKey(),value==null?"NA":value.toString(),status);
                var ids=eligible?pass:fail;
                ids.write(entry.getKey()); ids.newLine();
                if (eligible) retained++;
                if (value==null) missing++;
            }
        }
        if (values.isEmpty()) warnings.add("The "+f.table+" table has a header and no data rows. Check the export.");
        else if (retained==0) warnings.add("No "+f.table+" met the inclusive threshold "+cutoff+". Check the score column and its units.");
        if (missing>0) warnings.add(missing+" "+f.table+" have missing scores and were excluded. See "+f.table+".tsv.");
        var details=new LinkedHashMap<String,Object>();
        details.put("input",path.toAbsolutePath().normalize().toString());
        details.put("input_sha256",FollowupSupport.hash(path));
        details.put("identifier_column",idName); details.put("score_column",scoreName);
        details.put("threshold",cutoff.toString()); details.put("unique_ids",values.size()); details.put("retained",retained);
        details.put("below_threshold",values.size()-retained-missing); details.put("missing",missing);
        details.put("consistent_repeated_rows",repeated);
        if (f==SAMPLE) details.put("bare_input_units",units);
        manifest.put(f.table,details);
    }
    private static void checkMetric(Fields f,String scoreName) throws IOException {
        if (f==MARKER && Set.of("gcscore","gencall","gencallscore","gencall50","gencall10","origscore",
                "originalscore","clustersep","clusterseparation","callfreq","callrate").contains(key(scoreName)))
            throw new IOException(scoreName+" represents a different metric. Export the current per-marker GenTrain Score");
        if (f==SAMPLE && Set.of("callfreq","callfrequency","gentrainscore","gcscore","gencallscore").contains(key(scoreName)))
            throw new IOException("Use per-sample Call Rate. "+scoreName+" represents a different metric");
    }

    static String column(Map<String,Integer> names,String override,List<String> aliases,String flag) throws IOException {
        if (override!=null) {
            if (!names.containsKey(override)) throw new IOException("Column '"+override+"' specified by --"+flag+" is absent");
            return override;
        }
        var matches=new ArrayList<String>();
        for (String name:names.keySet()) {
            if (aliases.stream().anyMatch(alias->key(name).equals(key(alias)))) matches.add(name);
        }
        if (matches.size()!=1)
            throw new IOException("Expected one of "+aliases+"; found "+matches+". Select the source column with --"+flag);
        return matches.get(0);
    }

    private static String key(String name) {
        return name.toLowerCase(Locale.ROOT).replace(" ","").replace("_","").replace(".","");
    }

    static BigDecimal number(String raw,boolean percent,String label) throws IOException {
        try {
            var value=new BigDecimal(raw);
            if (percent) value=value.scaleByPowerOfTen(-2);
            if (value.signum()>=0 && value.compareTo(BigDecimal.ONE)<=0) return value.stripTrailingZeros();
        } catch (NumberFormatException | ArithmeticException invalid) {
            throw new IOException("Invalid decimal value for "+label+": "+raw,invalid);
        }
        throw new IOException("Out-of-range "+label+": "+raw+". Expected "+(percent?"0..100":"0..1")
                +". For bare sample percentages use --call-rate-unit percent");
    }
}
