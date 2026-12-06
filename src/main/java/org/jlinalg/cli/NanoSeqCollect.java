/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** The seven record streams consumed by the original NanoSeq 3.5.5 postprocessing tools. */
final class NanoSeqCollect {
    private NanoSeqCollect() {}
    private static final String PREFIX = "chrom,chromStart,context,commonSNP,shearwater,bulkASXS,bulkNM,"
            + "bulkForwardA,bulkForwardC,bulkForwardG,bulkForwardT,bulkForwardIndel,bulkReverseA,bulkReverseC,"
            + "bulkReverseG,bulkReverseT,bulkReverseIndel,dplxBreakpointBeg,dplxBreakpointEnd,";
    private static final String DEPTH = "dplxASXS,dplxCLIP,dplxNM,dplxfwdA,dplxfwdC,dplxfwdG,dplxfwdT,dplxfwdIndel,"
            + "dplxrevA,dplxrevC,dplxrevG,dplxrevT,dplxrevIndel,dplxCQfwdA,dplxCQfwdC,dplxCQfwdG,dplxCQfwdT,"
            + "dplxCQrevA,dplxCQrevC,dplxCQrevG,dplxCQrevT,bulkForwardTotal,bulkReverseTotal,dplxfwdTotal,"
            + "dplxrevTotal,left,right,qpos,";
    private static final Map<String,String> HEADERS = Map.of(
            "Coverage","count", "CallVsQpos","base,qpos,ismasked,count",
            "PyrVsMask","pyrcontext,ismasked,count","ReadBundles","fwd,rev,ismasked,isvariant,count",
            "Burdens","ismasked,isvariant,count",
            "Variants",PREFIX + "bundleType," + DEPTH + "call,isvariant,pyrcontext,stdcontext,pyrsub,stdsub,ismasked,dplxBarcode",
            "Mismatches",PREFIX + DEPTH + "mismatch,ismasked,dplxBarcode");

    static Map<String,Object> collect(Path manifest, Path products, Map<String,Object> receipt) throws IOException {
        var writers = new TreeMap<String,BufferedWriter>();
        var widths = new HashMap<String,Integer>();
        var counts = new TreeMap<String,Long>();
        var inputs = new LinkedHashMap<String,String>();
        var notes = new ArrayList<String>();
        long unknown = 0, empty = 0;
        String manifestHash = FollowupSupport.hash(manifest);
        try {
            for (var e : HEADERS.entrySet()) {
                var writer = Files.newBufferedWriter(products.resolve(e.getKey().toLowerCase(Locale.ROOT) + ".csv"));
                writers.put(e.getKey(),writer);
                writer.write(e.getValue()); writer.write('\n');
                widths.put(e.getKey(),e.getValue().split(",").length);
                counts.put(e.getKey(),0L);
            }
            for (String name : Files.readAllLines(manifest)) {
                if (name.isBlank() || name.startsWith("#")) continue;
                Path p = manifest.getParent().resolve(name).normalize().toRealPath();
                if (inputs.containsKey(p.toString())) throw new IOException("Duplicate partition in manifest: " + name);
                inputs.put(p.toString(),FollowupSupport.hash(p));
                boolean coverage = false, data = false;
                try (var lines = FollowupSupport.textReader(p)) {
                    String line;
                    while ((line = lines.readLine()) != null) {
                        if (line.isBlank() || line.startsWith("#")) continue;
                        data = true;
                        String[] fields = line.stripTrailing().split("\t",-1);
                        String kind = fields[0];
                        var writer = writers.get(kind);
                        if (writer == null) { unknown++; continue; }
                        int length = fields.length - 1;
                        int width = widths.get(kind);
                        boolean olderBarcode = (kind.equals("Variants") || kind.equals("Mismatches")) && length == width - 1;
                        if (length != width && !olderBarcode)
                            throw new IOException("Incorrect " + kind + " column count in " + name + ": " + length);
                        if (kind.equals("Coverage")) {
                            if (coverage || Long.parseLong(fields[1]) < 0) throw new IOException("Invalid Coverage record in " + name);
                            coverage = true;
                        }
                        for (int i = 1; i < fields.length; i++) {
                            if (i > 1) writer.write(',');
                            writer.write(fields[i]);
                        }
                        writer.write('\n');
                        counts.merge(kind,1L,Math::addExact);
                    }
                }
                if (!data) empty++;
                if (data && !coverage) throw new IOException("Missing final Coverage record in " + name);
            }
        } finally {
            IOException failure = null;
            for (var writer : writers.values()) {
                try { writer.close(); } catch (IOException e) { if (failure == null) failure = e; else failure.addSuppressed(e); }
            }
            if (failure != null) throw failure;
        }
        if (inputs.isEmpty()) throw new IOException("The manifest lists no partitions");
        if (!manifestHash.equals(FollowupSupport.hash(manifest))) throw new IOException("The caller manifest changed during collection");
        for (var entry : inputs.entrySet()) if (!FollowupSupport.hash(Path.of(entry.getKey())).equals(entry.getValue()))
            throw new IOException("Partition changed during collection: " + entry.getKey());
        receipt.put("caller_manifest_sha256",manifestHash);
        receipt.put("ordered_partition_sha256",inputs);
        if (unknown > 0) notes.add("The original collector skips unrecognized record types. Check the " + unknown + " omitted records and the caller release.");
        if (empty > 0) notes.add(empty + " partitions contained no records. Check the partition intervals and local duplex coverage.");
        if (counts.get("Variants") == 0) notes.add("The caller recorded no substitutions. Inspect duplex coverage, matched normal and caller thresholds.");
        return Map.of("partitions",inputs.size(),"record_counts",counts,"warnings",notes);
    }
}
