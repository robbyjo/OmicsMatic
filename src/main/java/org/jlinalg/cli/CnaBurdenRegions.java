/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.Impute5Original.Pin;
import static org.jlinalg.cli.PhmTables.*;

/** Use the same length-weighted caller as gatk-tools call-copy-ratio-segments. */
final class CnaBurdenRegions {
    private CnaBurdenRegions() {}

    static void read(Pin list, CnaBurden data, Map<String,Object> m, List<String> warnings) throws IOException {
        Path base = list.path().toAbsolutePath().getParent();
        Map<String,GatkCopyTable.Contig> dictionary = null;
        var pins = new ArrayList<Pin>();
        int flat = 0, empty = 0;
        try (var table = open(list.path(),"sample","group","path")) {
            if (!table.getHeaderNames().equals(List.of("sample","group","path")))
                throw new IOException("Use sample, group, path columns for the segment manifest");
            for (var row : table) {
                String id = field(row,"sample");
                long line = row.getRecordNumber();
                Pin file = Pin.read(base.resolve(field(row,"path")).normalize());
                pins.add(file);
                try (var metadata = new GatkCopyTable(file.path(),GatkCopyTable.SEGMENTS)) {
                    if (!metadata.sample.equals(id)) throw new IOException("Sample differs from @RG SM at manifest record "+line);
                    if (dictionary==null) dictionary = metadata.contigs;
                    else if (!dictionary.equals(metadata.contigs))
                        throw new IOException("Sequence dictionary mismatch at manifest record "+line);
                }
                var rows = GatkCopyTable.segments(file.path(),null,null,new ArrayList<>());
                int[] lengths = rows.stream().mapToInt(s -> s.end()-s.start()+1).toArray();
                double[] log2 = rows.stream().mapToDouble(GatkCopyTable.Segment::mean).toArray();
                var fit = GatkSegmentCaller.call(lengths,log2,.9,1.1,2,2);
                if (!Double.isFinite(fit.mean()) || !Double.isFinite(fit.sd()))
                    throw new IOException("UNDEFINED_BASELINE at manifest record "+line+
                            ". Check coverage and neutral segments. Withhold the cohort analysis");
                if (fit.sd()==0) flat++;
                List<CnaBurden.Event> calls = new ArrayList<>();
                for (int i=0;i<rows.size();i++) {
                    var r = rows.get(i);
                    if (r.points()==0) { empty++; continue; }
                    String kind = switch (fit.calls()[i]) {
                        case "+" -> "gain";
                        case "-" -> "loss";
                        case "0" -> null;
                        default -> throw new IOException("Unrecognized copy-ratio call");
                    };
                    if (kind!=null) calls.add(new CnaBurden.Event(r.contig(),kind));
                }
                data.add(id,field(row,"group"),calls.size());
                data.detail(id,calls.size(),calls);
            }
        }
        list.check();
        for (Pin pin : pins) pin.check();
        m.put("segment_file_sha256_in_order",pins.stream().map(Pin::sha256).toList());
        m.put("no_copy_points",empty);
        m.put("zero_spread_samples",flat);
        m.put("caller","GATK copy ratio, baseline [0.9,1.1], trimming and calling Z 2");
        if (empty>0) warnings.add("NO_COPY_POINTS. Excluded "+empty+" unsupported segments. Verify callable coverage.");
        if (flat>0) warnings.add("ZERO_SPREAD. Check the neutral baseline and rounding in "+flat+" samples.");
        warnings.add("Counted individual nonneutral segments. These depend on the segmentation and callable regions. "
                +"Gains and losses are relative shifts. No adjacent segments were merged.");
    }
}
