/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;

/** Write candidate calls once. Resolve duplicate groups before admitting BED rows. */
final class PlinkImportPanel implements AutoCloseable {
    private static final byte[] MAGIC={0x6c,0x1b,1};
    private final Path dir, bed, ledger;
    private final PlinkMakeBed.Settings cfg;
    private final PlinkImportIds ids;
    private final BitSet positions=new BitSet();
    private final BufferedWriter rows;
    private final OutputStream calls;
    private int candidates, lastChr, lastPos;

    PlinkImportPanel(Path dir,PlinkMakeBed.Settings cfg) throws IOException {
        this.dir=dir;
        this.cfg=cfg;
        bed=dir.resolve("panel.bed");
        ledger=dir.resolve("candidates.tmp");
        ids=new PlinkImportIds(dir);
        try {
            rows=Files.newBufferedWriter(ledger);
            try {
                calls=new BufferedOutputStream(Files.newOutputStream(bed));
                try { calls.write(MAGIC); }
                catch (IOException e) { calls.close(); throw e; }
            } catch (IOException e) { rows.close(); throw e; }
        } catch (IOException e) { ids.close(); throw e; }
    }

    void add(int shard,long line,int chr,int pos,String[] f,String id,String reason,
             byte[] packed,int missing,int alt) throws IOException {
        rows.write(shard+"\t"+line+"\t"+f[0]+"\t"+pos+"\t"+f[2]+"\t"+f[3]+"\t"+f[4]+"\t"+f[6]+"\t");
        if (reason!=null) {
            rows.write(".\t.\t.\t.\t"+reason+"\n");
            return;
        }
        ids.add(id);
        if (lastChr==chr && lastPos==pos) positions.set(candidates-1,candidates+1);
        lastChr=chr;
        lastPos=pos;
        rows.write(chr+"\t"+id+"\t"+missing+"\t"+alt+"\teligible\n");
        calls.write(packed);
        candidates++;
    }

    void finish(int samples,Map<String,Object> meta,List<String> warnings) throws IOException {
        rows.close();
        calls.close();
        BitSet repeated=ids.duplicates();
        if (!repeated.isEmpty() && !cfg.dropIds())
            throw new IOException("Duplicate variant IDs affect "+repeated.cardinality()
                    +" records. Check naming or choose --duplicate-ids exclude-all");
        var remove=(BitSet)repeated.clone();
        if (cfg.dropPositions()) remove.or(positions);
        if (remove.cardinality()==candidates)
            throw new IOException("No sites remain. Check site and duplicate filters");
        int width=(samples+3)/4;
        if (Files.size(bed)!=3L+(long)candidates*width) throw new IOException("Incomplete candidate calls");
        if (!remove.isEmpty()) compact(remove,width);
        if (!positions.isEmpty() || !repeated.isEmpty()) warnings.add("Review duplicate candidates in sites.tsv.gz."
                +" Repeated ID rows "+repeated.cardinality()+", repeated position rows "+positions.cardinality()
                +", removed rows "+remove.cardinality()+".");
        meta.put("candidate_sites",candidates);
        meta.put("repeated_id_rows",repeated.cardinality());
        meta.put("repeated_position_rows",positions.cardinality());
        meta.put("duplicate_rows_excluded",remove.cardinality());
        meta.put("variants",candidates-remove.cardinality());
        writeMetadata(repeated,remove);
        Files.delete(ledger);
    }

    private void compact(BitSet remove,int width) throws IOException {
        Path subset=dir.resolve("retained.tmp");
        try (var in=new BufferedInputStream(Files.newInputStream(bed));
             var out=new BufferedOutputStream(Files.newOutputStream(subset))) {
            in.skipNBytes(MAGIC.length);
            out.write(MAGIC);
            byte[] row=new byte[width];
            for (int i=0;i<candidates;i++) {
                if (in.readNBytes(row,0,width)!=width) throw new EOFException("Truncated call row");
                if (!remove.get(i)) out.write(row);
            }
        }
        Files.move(subset,bed,StandardCopyOption.REPLACE_EXISTING);
    }

    private void writeMetadata(BitSet repeated,BitSet remove) throws IOException {
        int ordinal=0, retained=0;
        try (var in=Files.newBufferedReader(ledger);
             var bim=Files.newBufferedWriter(dir.resolve("panel.bim"));
             var markers=Files.newBufferedWriter(dir.resolve("variants.txt"));
             var raw=Files.newOutputStream(dir.resolve("sites.tsv.gz"));
             var gzip=new GZIPOutputStream(raw);
             var audit=new BufferedWriter(new OutputStreamWriter(gzip,StandardCharsets.UTF_8))) {
            audit.write("shard\tline\tcontig\tpos\toriginal_id\tref\talt\tfilter\tchromosome\tcandidate_id"
                    +"\tmissing_calls\talt_count\tstatus\trepeated_id\trepeated_position\tbed_row\n");
            for (String s;(s=in.readLine())!=null;) {
                if (!s.endsWith("\teligible")) {
                    audit.write(s+"\t.\t.\t.\n");
                    continue;
                }
                boolean byId=repeated.get(ordinal), byPos=positions.get(ordinal);
                String flags="\t"+byId+"\t"+byPos+"\t";
                audit.write(s,0,s.length()-"eligible".length());
                if (remove.get(ordinal++)) audit.write("excluded_duplicate"+flags+".\n");
                else {
                    String[] f=s.split("\t",-1);
                    bim.write(f[8]+"\t"+f[9]+"\t0\t"+f[3]+"\t"+f[6]+"\t"+f[5]+"\n");
                    markers.write(f[9]+"\n");
                    audit.write("retained"+flags+(++retained)+"\n");
                }
            }
        }
        if (ordinal!=candidates || retained!=candidates-remove.cardinality())
            throw new IOException("Inconsistent site counts during BED admission");
    }

    @Override public void close() throws IOException {
        try (ids; rows; calls) { /* Close all three on failure as well as success. */ }
    }
}
