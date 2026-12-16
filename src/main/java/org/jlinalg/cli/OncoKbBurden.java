/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.apache.commons.csv.CSVRecord;

/** Counts distinct observed driver events within each sample, keeping uncertain events visible. */
final class OncoKbBurden {
    private static final int KEEP=1, OTHER=2, UNRESOLVED=4;
    private final String sampleColumn;
    private final List<String> eventKeys;
    private final boolean hasRoster;
    private final Map<String,Sample> samples = new LinkedHashMap<>();
    private long unidentifiedRows;

    private static final class Sample {
        final Map<List<String>,Integer> events = new HashMap<>();
        long rows, incomplete;
    }

    OncoKbBurden(Map<String,String> opts, Map<String,Object> manifest) throws IOException {
        sampleColumn=FollowupSupport.required(opts,"sample-column");
        eventKeys=OncoKbExport.names(FollowupSupport.required(opts,"event-keys"));
        if (eventKeys.contains(sampleColumn)) throw new IOException("Use --event-keys for event identity within each sample");
        hasRoster=opts.containsKey("sample-roster");
        if (hasRoster) {
            var source=OncoKbExport.Source.open(opts,"sample-roster",manifest);
            try (var roster=OncoKbExport.table(source.path())) {
                OncoKbExport.requireColumns(roster,List.of(sampleColumn));
                for (var row : roster) {
                    OncoKbExport.checkWidth(row,roster);
                    String id=row.get(sampleColumn);
                    if (OncoKbExport.missing(id) || samples.putIfAbsent(id,new Sample()) != null)
                        throw new IOException("Sample roster IDs must be distinct and complete. Check roster row "+row.getRecordNumber());
                }
            }
            source.verify();
        }
        manifest.put("burden_sample_column",sampleColumn);
        manifest.put("burden_event_keys",eventKeys);
        manifest.put("burden_sample_population",hasRoster?"provided roster":"observed input samples");
    }

    List<String> columns() {
        var required=new ArrayList<>(eventKeys);
        required.add(sampleColumn);
        return required;
    }

    void observe(CSVRecord row,String decision,String raw) throws IOException {
        String id=row.get(sampleColumn);
        if (OncoKbExport.missing(id)) { unidentifiedRows++; return; }
        if (hasRoster && !samples.containsKey(id)) throw new IOException("Input row "+row.getRecordNumber()+" names a sample absent from --sample-roster");
        var sample=samples.computeIfAbsent(id,k->new Sample());
        sample.rows++;
        var key=OncoKbExport.key(row,eventKeys);
        if (key==null) { sample.incomplete++; return; }
        int call=switch (decision) {
            case "RETAINED" -> KEEP;
            case "OTHER_LABEL" -> (raw.strip().equalsIgnoreCase("Unknown") || raw.strip().equalsIgnoreCase("Inconclusive")) ? UNRESOLVED : OTHER;
            default -> UNRESOLVED;
        };
        sample.events.merge(key,call,(a,b)->a|b);
    }
    void write(Path out,Map<String,Object> manifest,List<String> warnings) throws IOException {
        long uncertain=0, conflicts=0, incomplete=0, noRecords=0;
        try (var table=VariantScoreAnalysis.output(out,"burden.tsv","sample","input_rows","distinct_complete_events",
                "observed_driver_events","other_events","unresolved_events","discordant_events","incomplete_event_rows","coverage")) {
            for (var entry : samples.entrySet()) {
                Sample sample=entry.getValue();
                long selected=0, other=0, unknown=0, discordant=0;
                for (int state : sample.events.values()) {
                    switch (state) {
                        case KEEP -> selected++;
                        case OTHER -> other++;
                        case UNRESOLVED -> unknown++;
                        default -> discordant++;
                    }
                }
                table.printRecord(entry.getKey(),sample.rows,sample.events.size(),selected,other,unknown,discordant,
                        sample.incomplete,sample.rows==0?"NO_INPUT_ROWS":"OBSERVED");
                uncertain+=unknown; conflicts+=discordant; incomplete+=sample.incomplete;
                if(sample.rows==0) noRecords++;
            }
        }
        manifest.put("burden_unassigned_sample_rows",unidentifiedRows);
        if (unidentifiedRows+incomplete+conflicts+uncertain>0) warnings.add("Burden counts include only identified events with consistent selected classifications. Inspect burden.tsv. Rows lacking sample ID: "+unidentifiedRows+", rows lacking event keys: "+incomplete+", unresolved events: "+uncertain+", discordant events: "+conflicts+".");
        if(noRecords>0) warnings.add(noRecords+" roster samples have no input records. Check sequencing and assay coverage before interpreting zero observed drivers.");
    }
}
