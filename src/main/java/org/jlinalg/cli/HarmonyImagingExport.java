/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.charset.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

/** Summarizes named measurements from Harmony plate/object exports and deposited study tables. */
final class HarmonyImagingExport {
    private HarmonyImagingExport() {}
    private static final Set<String> OPTIONS=Set.of("input","out","layout","delimiter","encoding","column-list",
            "metric","metrics","group-by","positive-at-least","median","complete-prefix","range-column","min","max","range-rule","exclude-wells","complete-columns","exclusion-plate","plane");
    private static final String HELP="""
            harmony-imaging export --input FILE --out NEW [--layout harmony|table]
              [--metric EXACT_COLUMN | --metrics ONE_COLUMN_NAME_PER_LINE.txt | --column-list true]
              [--group-by COL1,COL2] [--positive-at-least NUMBER] [--median true|false]
              [--exclude-wells ROW_COLUMN.tsv] [--exclusion-plate PLATE_ID] [--plane SOURCE_VALUE]
              [--complete-prefix COLUMN_PREFIX | --complete-columns REQUIRED_NAMES.txt]
              [--range-column EXACT --min NUM --max NUM --range-rule closed|open]
              [--delimiter tab|comma] [--encoding UTF-8|UTF-16LE|UTF-16BE|windows-1252]
            The harmony layout locates the Row/Column table after the original export preamble.
            The table layout reads the first nonblank record as the header of a deposited study table.
            Default groups are well and any timepoint/plane columns for Harmony, or all rows for tables.
            columns.tsv lists exact source column names. observations.tsv retains selected original values.
            summary.tsv gives counts, missingness and numeric distributions by group and metric.
            Medians use the middle observed value or the midpoint of the two middle values.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || (args.length==1 && Set.of("--help","-h","help").contains(args[0]))) {
            out.print(HELP); return 0;
        }
        try {
            var options=FollowupSupport.options(args,OPTIONS);
            Path input=Path.of(FollowupSupport.required(options,"input"));
            return VariantScoreAnalysis.execute("Harmony imaging","export",options,out,err,
                    (dir,manifest,warnings)->review(input,options,dir,manifest,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See harmony-imaging export --help.");
            return 2;
        }
    }

    private static BufferedReader reader(Path file,String charset) throws IOException {
        var raw=new BufferedInputStream(Files.newInputStream(file));
        try {
            raw.mark(3);
            boolean compressed=raw.read()==31 && raw.read()==139;
            raw.reset();
            var in=new BufferedInputStream(compressed ? new GZIPInputStream(raw) : raw);
            in.mark(3);
            int first=in.read(), second=in.read(), third=in.read();
            in.reset();
            Charset encoding = switch (charset) {
                case "auto","UTF-8" -> StandardCharsets.UTF_8;
                case "UTF-16LE" -> StandardCharsets.UTF_16LE;
                case "UTF-16BE" -> StandardCharsets.UTF_16BE;
                case "windows-1252" -> Charset.forName("windows-1252");
                default -> throw new IOException("Unsupported encoding: "+charset);
            };
            Charset bom=null;
            int skip=0;
            if (first==0xff && second==0xfe) { bom=StandardCharsets.UTF_16LE; skip=2; }
            if (first==0xfe && second==0xff) { bom=StandardCharsets.UTF_16BE; skip=2; }
            if (first==0xef && second==0xbb && third==0xbf) { bom=StandardCharsets.UTF_8; skip=3; }
            if (bom!=null) {
                if (!charset.equals("auto") && !encoding.equals(bom))
                    throw new IOException("Declared encoding conflicts with the input byte-order mark");
                encoding=bom;
                in.skipNBytes(skip);
            }
            return new BufferedReader(new InputStreamReader(in,encoding.newDecoder()));
        } catch (IOException | RuntimeException ex) { raw.close(); throw ex; }
    }

    private static List<String> metrics(Map<String,String> opts,boolean list) throws IOException {
        if (list) {
            if (opts.containsKey("metric") || opts.containsKey("metrics"))
                throw new IOException("Choose --column-list or select metrics");
            return List.of();
        }
        if (opts.containsKey("metric")==opts.containsKey("metrics"))
            throw new IOException("Select --metric, --metrics, or --column-list true to discover the columns");
        List<String> names=opts.containsKey("metric") ? List.of(opts.get("metric"))
                : Files.readAllLines(Path.of(opts.get("metrics")),StandardCharsets.UTF_8);
        if (names.isEmpty() || names.stream().anyMatch(String::isBlank) || new HashSet<>(names).size()!=names.size())
            throw new IOException("Provide each nonblank measurement column once");
        return names;
    }

    static int index(List<String> header,String name) throws IOException {
        int i=header.indexOf(name);
        if (i<0 || i!=header.lastIndexOf(name)) throw new IOException("Column must occur exactly once: "+name+". Inspect columns.tsv with --column-list true");
        return i;
    }

    static boolean emptyValue(String s) {
        return s.isEmpty() || s.equals("NA") || s.equals("N/A") || s.equals("NaN") || s.equals(".");
    }

    static BigDecimal numeric(String raw,long row,String name) throws IOException {
        String text=raw.strip();
        if (emptyValue(text)) return null;
        try { return new BigDecimal(text); }
        catch (NumberFormatException ex) { throw new IOException("Invalid numeric measurement at source record "+row+", column "+name+": "+raw); }
    }

    private static String value(BigDecimal x) { return x==null ? "NA" : x.stripTrailingZeros().toPlainString(); }

    private static final class Stats {
        long observed,missing,positive;
        BigDecimal sum=BigDecimal.ZERO,min,max;
        final List<BigDecimal> values;
        Stats(boolean median) { values=median ? new ArrayList<>() : null; }
        void accept(BigDecimal x,BigDecimal threshold) {
            if (x==null) { missing++; return; }
            observed++;
            sum=sum.add(x);
            min=min==null || x.compareTo(min)<0 ? x : min;
            max=max==null || x.compareTo(max)>0 ? x : max;
            if (values!=null) values.add(x);
            if (threshold!=null && x.compareTo(threshold)>=0) positive++;
        }
        BigDecimal median() {
            if (values==null || values.isEmpty()) return null;
            values.sort(BigDecimal::compareTo);
            int i=values.size()/2;
            return values.size()%2==1 ? values.get(i) : values.get(i-1).add(values.get(i)).divide(BigDecimal.valueOf(2));
        }
        BigDecimal ratio(BigDecimal numerator) {
            return observed==0 ? null : numerator.divide(BigDecimal.valueOf(observed),MathContext.DECIMAL128);
        }
    }

    private static List<String> groups(Map<String,String> opts,List<String> header,boolean harmony) throws IOException {
        List<String> names=new ArrayList<>();
        if (opts.containsKey("group-by")) {
            for (String name:opts.get("group-by").split(",",-1)) {
                String col=name.strip();
                if (col.isEmpty() || names.contains(col)) throw new IOException("Use distinct named --group-by columns");
                names.add(col);
            }
        } else if (harmony) {
            names.add("Row"); names.add("Column");
            for (String col:List.of("Timepoint","Plane")) if (header.contains(col)) names.add(col);
        }
        return List.copyOf(names);
    }

    private static int[] positions(List<String> header,List<String> names) throws IOException {
        int[] result=new int[names.size()];
        for (int i=0;i<names.size();i++) result[i]=index(header,names.get(i));
        return result;
    }

    private static List<String> select(CSVRecord row,int[] positions) {
        List<String> values=new ArrayList<>(positions.length);
        for (int pos:positions) values.add(row.get(pos));
        return values;
    }

    private static VariantScoreAnalysis.TableWriter output(Path dir,String file,List<String> header) throws IOException {
        return VariantScoreAnalysis.output(dir,file,header.toArray(String[]::new));
    }

    private static List<String> with(List<String> prefix,String... suffix) {
        List<String> out=new ArrayList<>(prefix);
        out.addAll(List.of(suffix));
        return out;
    }

    private static List<String> header(Iterator<CSVRecord> records,boolean harmony,Path dir) throws IOException {
        try (var pre=VariantScoreAnalysis.output(dir,"preamble.tsv","source_record","position","value")) {
            while (records.hasNext()) {
                CSVRecord row=records.next();
                List<String> cells=new ArrayList<>(row.toList());
                if (cells.stream().allMatch(String::isBlank)) continue;
                if (!harmony || (cells.contains("Row") && cells.contains("Column"))) {
                    while (!cells.isEmpty() && cells.get(cells.size()-1).isEmpty()) cells.remove(cells.size()-1);
                    return cells;
                }
                for (int i=0;i<cells.size();i++) if (!cells.get(i).isEmpty()) pre.printRecord(row.getRecordNumber(),i+1,cells.get(i));
            }
        }
        throw new IOException("No measurement header found. For a deposited table use --layout table and its delimiter");
    }

    private static void review(Path input,Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        String layout=opts.getOrDefault("layout","harmony");
        if (!Set.of("harmony","table").contains(layout)) throw new IOException("Choose --layout harmony or table");
        boolean harmony=layout.equals("harmony");
        String separator=opts.getOrDefault("delimiter","tab");
        if (!Set.of("tab","comma").contains(separator)) throw new IOException("Choose --delimiter tab or comma");
        boolean list=FollowupSupport.bool(opts,"column-list",false);
        boolean median=FollowupSupport.bool(opts,"median",true);
        List<String> names=metrics(opts,list);
        BigDecimal threshold=null;
        if (opts.containsKey("positive-at-least")) {
            threshold=numeric(opts.get("positive-at-least"),0,"--positive-at-least");
            if (threshold==null) throw new IOException("Supply a finite --positive-at-least cutoff");
        }
        String digest=FollowupSupport.hash(input);
        String encoding=opts.getOrDefault("encoding","auto");
        var format=CSVFormat.DEFAULT.builder().setDelimiter(separator.equals("tab") ? '\t' : ',')
                .setIgnoreEmptyLines(false).get();
        try (var stream=reader(input,encoding); CSVParser parser=format.parse(stream)) {
            var records=parser.iterator();
            List<String> fields=header(records,harmony,dir);
            try (var columns=VariantScoreAnalysis.output(dir,"columns.tsv","position","source_column")) {
                for (int i=0;i<fields.size();i++) columns.printRecord(i+1,fields.get(i));
            }
            manifest.put("input_sha256",digest);
            manifest.put("layout",layout);
            manifest.put("delimiter",separator);
            manifest.put("encoding_option",encoding);
            manifest.put("source_column_count",fields.size());
            manifest.put("column_list_only",list);
            if (!list) {
                List<String> keys=groups(opts,fields,harmony);
                int[] groupPositions=positions(fields,keys), metricPositions=positions(fields,names);
                var identity=new ArrayList<>(keys);
                if (harmony) for (String col:List.of("Row","Column","Plane","Timepoint","Field","Object No"))
                    if (fields.contains(col) && !identity.contains(col)) identity.add(col);
                var display=new ArrayList<>(identity);
                for (String name:names) if (!display.contains(name)) display.add(name);
                int[] displayPositions=positions(fields,display), identityPositions=positions(fields,identity);
                manifest.put("group_columns",keys);
                manifest.put("metrics",names);
                manifest.put("compute_median",median);
                manifest.put("positive_at_least",value(threshold));
                var selection=new HarmonyImagingSelection(opts,fields,manifest);
                var summaries=new LinkedHashMap<List<String>,List<Stats>>();
                long dataRows=0, missing=0, incompleteGroups=0;
                var observationHeader=new ArrayList<>(List.of("source_record"));
                observationHeader.addAll(display);
                try (var out=output(dir,"observations.tsv",observationHeader);
                     var exclusions=output(dir,"excluded.tsv",with(identity,"source_record","reason"));
                     var summary=output(dir,"summary.tsv",with(keys,"metric","n_rows","n","missing","sum","mean","median",
                             "min","max","positive","positive_fraction"))) {
                    while (records.hasNext()) {
                        CSVRecord row=records.next();
                        if (row.size()==1 && row.get(0).isBlank()) continue;
                        if (row.size()<fields.size()) throw new IOException("Too few cells at source record "+row.getRecordNumber());
                        for (int i=fields.size();i<row.size();i++)
                            if (!row.get(i).isEmpty()) throw new IOException("Unexpected extra cell at source record "+row.getRecordNumber());
                        dataRows++;
                        String reason=selection.exclusion(row);
                        if (reason!=null) {
                            selection.exclusions.merge(reason,1L,Long::sum);
                            var excluded=with(select(row,identityPositions),Long.toString(row.getRecordNumber()),reason);
                            exclusions.printRecord(excluded.toArray());
                            continue;
                        }
                        var group=select(row,groupPositions);
                        if (group.stream().anyMatch(String::isBlank)) incompleteGroups++;
                        var stats=summaries.computeIfAbsent(group,ignored -> {
                            List<Stats> items=new ArrayList<>(names.size());
                            for (int i=0;i<names.size();i++) items.add(new Stats(median));
                            return items;
                        });
                        for (int j=0;j<metricPositions.length;j++) {
                            BigDecimal x=numeric(row.get(metricPositions[j]),row.getRecordNumber(),names.get(j));
                            if (x==null) missing++;
                            stats.get(j).accept(x,threshold);
                        }
                        var observation=new ArrayList<Object>(display.size()+1);
                        observation.add(row.getRecordNumber());
                        observation.addAll(select(row,displayPositions));
                        out.printRecord(observation.toArray());
                    }
                    for (var entry:summaries.entrySet()) {
                        for (int j=0;j<names.size();j++) {
                            Stats s=entry.getValue().get(j);
                            var result=with(entry.getKey(),names.get(j),Long.toString(s.observed+s.missing),
                                    Long.toString(s.observed),Long.toString(s.missing),value(s.observed==0 ? null : s.sum),
                                    value(s.ratio(s.sum)),value(s.median()),value(s.min),value(s.max),
                                    threshold==null ? "NA" : Long.toString(s.positive),
                                    threshold==null ? "NA" : value(s.ratio(BigDecimal.valueOf(s.positive))));
                            summary.printRecord(result.toArray());
                        }
                    }
                }
                manifest.put("source_data_rows",dataRows);
                long excluded=selection.exclusions.values().stream().mapToLong(Long::longValue).sum();
                manifest.put("included_rows",dataRows-excluded);
                manifest.put("exclusion_counts",selection.exclusions);
                if (dataRows>0 && excluded==dataRows) warnings.add("Every source row was excluded. Inspect excluded.tsv and the selected filters.");
                manifest.put("groups",summaries.size());
                manifest.put("missing_observations",missing);
                manifest.put("rows_with_blank_group_fields",incompleteGroups);
                if (incompleteGroups>0) warnings.add("Retained "+incompleteGroups+" rows with blank group fields. Inspect their group labels before interpreting pooled measurements.");
                if (dataRows==0) warnings.add("The export contains a header and zero observations. Check the selected population and export.");
                if (missing>0) warnings.add("Excluded "+missing+" missing metric values from numerical summaries. See observations.tsv and the n and missing columns.");
            }
        } catch (UncheckedIOException ex) {
            throw new IOException("Cannot read the delimited observations. Check the format and encoding: "+ex.getCause().getMessage(),ex);
        }
        if (!digest.equals(FollowupSupport.hash(input))) throw new IOException("Source export changed during review");
    }
}
