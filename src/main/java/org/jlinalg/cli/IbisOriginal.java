/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.ByteOrder;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Runs the pinned, unphased IBIS detector and checks the original scientific products. */
final class IbisOriginal {
    private IbisOriginal() {}
    static final String HELP = """
            ibis original --bfile PREFIX --out NEW [--executable FILE]
                [--ibd2 true|false --hbd true|false --print-coef true|false]
                [--min-length CM --min-markers N --error-rate FRACTION]
                [--min-length2 CM --min-markers2 N --error-rate2 FRACTION]
                [--min-length-hbd CM --min-markers-hbd N --error-rate-hbd FRACTION]
                [--chromosome NAME --no-convert true|false --max-distance CM]
                [--threads N --gzip true|false --binary true|false --no-fam-id true|false]
                [--timeout-seconds N]
            PREFIX names a variant-major PLINK BED/BIM/FAM trio. Raw products are under original/.
            Set IBIS_EXECUTABLE or --executable to select the original 1.20.9 detector.
            """;
    private static final Map<String,String> FLAGS = Map.of("ibd2","-2","hbd","-hbd","print-coef","-printCoef",
            "no-convert","-noConvert","gzip","-gzip","binary","-bin","no-fam-id","-noFamID");
    private static final Map<String,String> NUMBERS = Map.of("min-length","-mL","min-length2","-mL2",
            "min-length-hbd","-mLH","error-rate","-er","error-rate2","-er2","error-rate-hbd","-erH","max-distance","-maxDist");
    private static final Map<String,String> INTEGERS = Map.of("min-markers","-mt","min-markers2","-mt2",
            "min-markers-hbd","-mtH","threads","-t");
    private static final String BANNER = "IBIS Segment Caller!  v1.20.9 ";

    static final String LARGE_PANEL_WARNING = "WARNING. IBIS 1.20.9 can misread diploid genotypes in samples 33–64 of each 64-person block. This compiler-dependent defect can produce false chromosome-wide IBD and corrupt HBD and coefficients. Treat this run as an unverified source result. For every intended pair, rerun the original in a panel containing at most 32 participants and retain each pair once, or use the independent native detector.";

    static int run(String op,String[] args,PrintStream out,PrintStream err) {
        try {
            if (!op.equals("original")) throw new IllegalArgumentException("Unknown IBIS operation "+op);
            var allowed = new HashSet<>(Set.of("bfile","out","executable","timeout-seconds","chromosome"));
            allowed.addAll(FLAGS.keySet());
            allowed.addAll(NUMBERS.keySet());
            allowed.addAll(INTEGERS.keySet());
            var options = FollowupSupport.options(args,allowed);
            int[] code = {0};
            FollowupSupport.externalTransaction(options,"ibis-original",(dir,manifest)->{
                Path raw = Files.createDirectory(dir.resolve("original"));
                var warnings = new LinkedHashSet<String>();
                try {
                    Path prefix = Path.of(FollowupSupport.required(options,"bfile")).toAbsolutePath().normalize();
                    List<String> flags = arguments(options);
                    long samples=inspectPanel(prefix,options,manifest);
                    if (samples>32) warnings.add(LARGE_PANEL_WARNING);
                    String bin = FollowupSupport.executable(options.getOrDefault("executable",System.getenv().getOrDefault("IBIS_EXECUTABLE",
                            Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","ibis","1.20.9","bin","ibis").toString())));
                    int timeout = FollowupSupport.integer(options,"timeout-seconds",86400,1,Integer.MAX_VALUE);
                    invoke(List.of(bin),raw,raw.resolve("version.log"),Math.min(60,timeout));
                    try (var log = Files.newBufferedReader(raw.resolve("version.log"))) {
                        String first = log.readLine();
                        if (first == null || !first.startsWith(BANNER)) throw new FileNotFoundException("Expected the IBIS 1.20.9 release banner");
                    }
                    var command = new ArrayList<>(List.of(bin,"-b",prefix.toString(),"-o","ibis"));
                    command.addAll(flags);
                    manifest.put("source_commit","664c53088181dd4b5b1b246a9ab69456d42b202c");
                    manifest.put("genetio_commit","4bd7e1570478df3e8fd53e03c535bfdefc3b6507");
                    manifest.put("arguments",command.subList(1,command.size()));
                    int status = invoke(command,raw,raw.resolve("external.log"),timeout);
                    long reported = readLog(raw.resolve("external.log"),warnings);
                    if (status != 0 || reported < 0) throw new IOException("IBIS returned "+status+" and reported "+reported+" total segments");
                    var counts = verifyProducts(raw,options);
                    long actual = counts.get("IBD1")+counts.get("IBD2");
                    if (actual != reported) throw new IOException("Original segment file has "+actual+" records while IBIS reported "+reported);
                    if (actual == 0) warnings.add("WARNING. IBIS completed with zero pairwise segments. Check marker density, map units and thresholds before interpreting this result.");
                    manifest.put("row_counts",counts);
                    try (var table=Files.newBufferedWriter(dir.resolve("summary.tsv"))) {
                        table.write("record_type\tcount\n");
                        for (var e:counts.entrySet()) table.write(e.getKey()+"\t"+e.getValue()+"\n");
                    }
                } catch (NoSuchFileException | FileNotFoundException e) {
                    code[0]=3;
                    warnings.add("SKIP3. "+e.getMessage()+". Restore the PLINK trio or install IBIS 1.20.9 and supply --executable, then rerun.");
                } catch (Exception e) {
                    if (e instanceof InterruptedException) Thread.currentThread().interrupt();
                    code[0]=2;
                    warnings.add("FAIL2. "+e.getMessage()+". Check the PLINK files, map and diagnostics/external.log, then rerun into a new directory.");
                }
                if (code[0]!=0) Files.move(raw,dir.resolve("diagnostics"));
                String state=code[0]==2?"failed":code[0]==3?"skipped":warnings.isEmpty()?"completed":"completed-with-warnings";
                manifest.put("analysis_status",state);
                manifest.put("warnings",warnings);
                Files.writeString(dir.resolve("analysis-status.json"),"{\"status\":\""+state+"\",\"exit_code\":"+code[0]+"}\n");
                if (!warnings.isEmpty()) Files.writeString(dir.resolve("WARNINGS.md"),String.join("\n\n",warnings)+"\n");
            });
            Path dest=Path.of(options.get("out"));
            if (Files.isRegularFile(dest.resolve("WARNINGS.md"))) err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if (code[0]==0) out.println("Wrote original IBIS results to "+dest);
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+". See ibis --help.");
            return 2;
        }
    }

    static List<String> arguments(Map<String,String> o) {
        if (FollowupSupport.bool(o,"gzip",false) && FollowupSupport.bool(o,"binary",false))
            throw new IllegalArgumentException("IBIS 1.20.9 cannot combine --binary true and --gzip true. Choose one format");
        var args = new ArrayList<String>();
        for (String key:new TreeSet<>(FLAGS.keySet()))
            if (FollowupSupport.bool(o,key,false)) args.add(FLAGS.get(key));
        for (String key:new TreeSet<>(NUMBERS.keySet())) {
            if (!o.containsKey(key)) continue;
            double v=FollowupSupport.number(o,key,0);
            boolean rate=key.startsWith("error-rate");
            if (v<0 || (rate && v>1) || (!rate && v==0)) throw new IllegalArgumentException("Invalid --"+key+" "+v);
            args.add(NUMBERS.get(key)); args.add(o.get(key));
        }
        for (String key:new TreeSet<>(INTEGERS.keySet())) {
            if (!o.containsKey(key)) continue;
            int v=FollowupSupport.integer(o,key,1,1,Integer.MAX_VALUE);
            args.add(INTEGERS.get(key)); args.add(Integer.toString(v));
        }
        if (o.containsKey("chromosome")) { args.add("-chr"); args.add(FollowupSupport.required(o,"chromosome")); }
        if (o.keySet().stream().anyMatch(k->k.endsWith("2") && !k.equals("ibd2")) && !FollowupSupport.bool(o,"ibd2",false))
            throw new IllegalArgumentException("IBD2 thresholds require --ibd2 true");
        if (o.keySet().stream().anyMatch(k->k.endsWith("-hbd")) && !FollowupSupport.bool(o,"hbd",false))
            throw new IllegalArgumentException("HBD thresholds require --hbd true");
        return args;
    }

    private static long inspectPanel(Path prefix,Map<String,String> options,Map<String,Object> manifest) throws IOException {
        var digests=new LinkedHashMap<String,String>();
        for (String ext:List.of(".fam",".bim",".bed")) {
            Path p=Path.of(prefix+ext);
            if (!Files.isRegularFile(p)) throw new NoSuchFileException("Missing input "+p);
            digests.put(ext,FollowupSupport.hash(p));
        }
        long samples=0, markers=0, placed=0;
        String chr=options.get("chromosome");
        try (var rows=Files.newBufferedReader(Path.of(prefix+".fam"))) {
            Set<String> keys=new HashSet<>();
            boolean noFams=FollowupSupport.bool(options,"no-fam-id",false);
            for (String row;(row=rows.readLine())!=null;) {
                String[] f=row.strip().split("\\s+");
                if (f.length!=6) throw new IOException("FAM row "+(samples+1)+" requires six fields");
                String id=noFams?f[1]:f[0]+"\t"+f[1];
                if (!keys.add(id)) throw new IOException("Ambiguous sample ID in FAM at row "+(samples+1));
                samples++;
            }
        }
        try (var rows=Files.newBufferedReader(Path.of(prefix+".bim"))) {
            for (String row;(row=rows.readLine())!=null;) {
                markers++;
                String[] f=row.strip().split("\\s+");
                if (f.length!=6) throw new IOException("BIM row "+markers+" requires six fields");
                if (Integer.parseInt(f[3])>0 && (chr==null || chr.equals(f[0]))) placed++;
                FollowupSupport.finite(f[2],"BIM genetic map at row "+markers);
            }
        }
        if (samples==0 || placed==0) throw new IOException("No samples or placed markers for the requested chromosome selection");
        Path bed=Path.of(prefix+".bed");
        long expected=Math.addExact(3L,Math.multiplyExact(markers,(samples+3)/4));
        try (var stream=Files.newInputStream(bed)) {
            if (!Arrays.equals(stream.readNBytes(3),new byte[]{0x6c,0x1b,1}) || Files.size(bed)!=expected)
                throw new IOException("Variant-major PLINK BED magic/size does not match the BIM/FAM dimensions");
        }
        manifest.put("plink_input_sha256",digests);
        manifest.put("samples",samples);
        manifest.put("bim_records",markers);
        manifest.put("placed_markers_in_selection",placed);
        return samples;
    }

    private static int invoke(List<String> args,Path dir,Path log,int timeout) throws Exception {
        Process process;
        try { process=new ProcessBuilder(args).directory(dir.toFile()).redirectErrorStream(true).redirectOutput(log.toFile()).start(); }
        catch (IOException e) { throw new FileNotFoundException("Could not execute "+args.get(0)+" ("+e.getMessage()+")"); }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Original IBIS exceeded --timeout-seconds");
            return process.exitValue();
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
            }
        }
    }

    private static long readLog(Path log,Set<String> warnings) throws IOException {
        long total=-1, omitted=0;
        try (var in=Files.newBufferedReader(log)) {
            for (String line;(line=in.readLine())!=null;) {
                if (line.startsWith("Omitting marker ")) omitted++;
                if (line.contains("Setting genetic position from physical"))
                    warnings.add("WARNING. IBIS derived its genetic distances from physical positions because the first two retained markers had zero genetic positions. Supply an assembly-matched recombination map for map-based inference.");
                if (line.contains("Morgan input detected"))
                    warnings.add("WARNING. IBIS multiplied the genetic map by 100 after detecting a chromosome ending below 6 units. If input coordinates already use centimorgans, rerun with --no-convert true.");
                if (line.contains("WARNING") && !line.contains("Setting genetic position from physical"))
                    warnings.add("WARNING. IBIS reported "+line.strip()+". Review original/external.log.");
                int i=line.indexOf("Total Segments Found:");
                if (i>=0) total=Long.parseLong(line.substring(i+"Total Segments Found:".length()).trim());
            }
        }
        if (omitted>0) warnings.add("WARNING. IBIS omitted "+omitted+" markers. Review the marker messages in external.log and confirm physical map coverage.");
        return total;
    }

    private static Map<String,Long> verifyProducts(Path raw,Map<String,String> o) throws IOException {
        boolean gzip=FollowupSupport.bool(o,"gzip",false);
        String ext=gzip?".gz":"";
        long[] pair=new long[2];
        if (FollowupSupport.bool(o,"binary",false)) {
            Path p=raw.resolve("ibis.bseg"+ext);
            try (InputStream file=new BufferedInputStream(Files.newInputStream(requiredProduct(p)));
                 DataInputStream in=new DataInputStream(file)) {
                if (in.readUnsignedByte()!=129) throw new IOException("Unexpected BSEG version");
                int n=in.readInt();
                if (ByteOrder.nativeOrder()==ByteOrder.LITTLE_ENDIAN) n=Integer.reverseBytes(n);
                if (n<2 || n>1<<24) throw new IOException("Invalid BSEG chromosome name table size");
                byte[] names=in.readNBytes(n);
                if (names.length!=n || names[n-1]!=0 || in.readUnsignedByte()>1) throw new IOException("Incomplete BSEG header");
                byte[] record=new byte[35];
                while (true) {
                    int size=in.readNBytes(record,0,record.length);
                    if (size==0) break;
                    int type=record[18];
                    if (size!=35 || type<1 || type>2) throw new IOException("Invalid or truncated BSEG record");
                    pair[type-1]++;
                }
            }
        } else {
            try (var in=FollowupSupport.textReader(requiredProduct(raw.resolve("ibis.seg"+ext)))) {
                for (String row;(row=in.readLine())!=null;) {
                    String[] f=row.split("\t",-1);
                    if (f.length!=12 || !(f[5].equals("IBD1") || f[5].equals("IBD2"))) throw new IOException("Malformed original .seg row");
                    FollowupSupport.finite(f[8],"IBD length");
                    pair[f[5].equals("IBD1")?0:1]++;
                }
            }
        }
        var counts=new LinkedHashMap<String,Long>();
        counts.put("IBD1",pair[0]); counts.put("IBD2",pair[1]);
        boolean hbd=FollowupSupport.bool(o,"hbd",false);
        if (hbd) counts.put("HBD",countTable(raw.resolve("ibis.hbd"+ext),11,null));
        if (FollowupSupport.bool(o,"print-coef",false)) {
            counts.put("kinship_pairs",countTable(raw.resolve("ibis.coef"+ext),6,"Individual1\tIndividual2\tKinship_Coefficient\tIBD2_Fraction\tSegment_Count\tDegree"));
            if (hbd) counts.put("inbreeding_samples",countTable(raw.resolve("ibis.incoef"+ext),3,"Individual\tInbreed_Coefficient\tSegment_Count"));
        }
        return counts;
    }

    private static long countTable(Path path,int columns,String header) throws IOException {
        try (var in=FollowupSupport.textReader(requiredProduct(path))) {
            if (header!=null && !header.equals(in.readLine())) throw new IOException("Invalid original header in "+path.getFileName());
            long n=0;
            for (String row;(row=in.readLine())!=null;n++) {
                String[] f=row.split("\t",-1);
                if (f.length!=columns || (header==null && !f[4].equals("HBD"))) throw new IOException("Malformed original table "+path.getFileName());
            }
            return n;
        }
    }
    private static Path requiredProduct(Path p) throws IOException {
        if (!Files.isRegularFile(p)) throw new IOException("Original IBIS did not produce "+p.getFileName());
        return p;
    }
}