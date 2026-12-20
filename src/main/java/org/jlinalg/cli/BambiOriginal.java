/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.security.MessageDigest;
import java.util.*;
import java.util.concurrent.TimeUnit;
import htsjdk.samtools.*;
import htsjdk.samtools.util.BlockCompressedInputStream;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.jlinalg.cli.FollowupSupport.hash;

/** Invoke a trusted local Sanger bambi program. Do not forward read names or sequence diagnostics. */
final class BambiOriginal {
    private final Path exe, dir;
    private final int timeout;
    private final String checksum;

    BambiOriginal(Path exe, String version, int timeout, Path dir, Map<String,Object> manifest) throws Exception {
        this.exe=exe;
        this.timeout=timeout;
        this.dir=dir;
        checksum=hash(exe);
        manifest.put("executable_sha256",checksum);
        Path message=dir.resolve("version.txt");
        invoke(List.of("--version-only"),message);
        if (Files.size(message)>4096) throw new IOException("Unexpected bambi --version-only output");
        String actual=Files.readString(message).strip();
        if (!actual.startsWith(version+"+htslib-") || !actual.matches("[A-Za-z0-9+._-]+"))
            throw new IOException("Supply bambi "+version+" with its linked HTSlib. Check --version-only");
        manifest.put("runtime",actual);
    }

    void unchanged() throws IOException {
        if (!checksum.equals(hash(exe))) throw new IOException("Executable changed during analysis");
    }

    private void invoke(List<String> args,Path stdout) throws Exception {
        var command=new ArrayList<String>();
        command.add(exe.toString());
        command.addAll(args);
        Path trace=dir.resolve("private.stderr");
        var builder=new ProcessBuilder(command).directory(dir.toFile()).redirectError(trace.toFile());
        builder.redirectOutput(stdout==null ? ProcessBuilder.Redirect.DISCARD : ProcessBuilder.Redirect.to(stdout.toFile()));
        Process p;
        try {
            p=builder.start();
        } catch (IOException e) {
            throw new BambiCli.Missing("Check --executable and permission to run Sanger bambi");
        }
        try {
            p.getOutputStream().close();
            if (!p.waitFor(timeout,TimeUnit.SECONDS))
                throw new IOException("bambi timed out. Check input size and --timeout-seconds");
            if (p.exitValue()!=0) {
                if (args.get(0).equals("--version-only") && (p.exitValue()==126 || p.exitValue()==127))
                    throw new BambiCli.Missing("Restore bambi executable dependencies and check --version-only");
                throw new IOException("bambi "+args.get(0)+" exited "+p.exitValue()
                        + ". Check the program version and inputs privately");
            }
        } finally {
            if (p.isAlive()) {
                p.descendants().forEach(ProcessHandle::destroyForcibly);
                p.destroyForcibly().waitFor();
            }
        }
        // Historical tools may return success after an input problem. Do not publish uncertain data.
        if (Files.size(trace)!=0)
            throw new IOException("bambi "+args.get(0)+" emitted diagnostics. Check the runtime and source data"
                    + " privately before using the output");
    }

    Path convert(Path intensity, int lane, boolean noFilter, Map<String,Object> manifest) throws Exception {
        Path root=intensity.getParent().getParent();
        if (dir.toRealPath().startsWith(root.toRealPath()))
            throw new IOException("Choose an output directory outside the input run folder");
        String before=inventory(root,intensity);
        manifest.put("run_metadata_sha256",before);
        Path bam=dir.resolve("reads.bam");
        List<String> args=new ArrayList<>(List.of("i2b","-i",intensity.toString(),"-l",String.valueOf(lane),
                "-o",bam.toString(),"-t","4"));
        if (noFilter) args.add("--no-filter");
        invoke(args,null);
        if (!before.equals(inventory(root,intensity)))
            throw new IOException("Run folder changed. Wait for the sequencing run to finish");
        if (!Files.isRegularFile(bam,LinkOption.NOFOLLOW_LINKS)
                || BlockCompressedInputStream.checkTermination(bam)!=BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
            throw new IOException("Missing or incomplete i2b BAM. Check lane, tile and cycle files");
        return bam;
    }

    // A metadata stability check for completed, potentially multi-terabyte run directories.
    private static String inventory(Path root,Path intensity) throws Exception {
        var md=MessageDigest.getInstance("SHA-256");
        try (var top=Files.list(root); var files=Files.walk(intensity)) {
            var metadata=top.filter(f->f.getFileName().toString().toLowerCase(Locale.ROOT).endsWith(".xml"));
            for (var p : java.util.stream.Stream.concat(metadata,files).sorted().toList()) {
                var a=Files.readAttributes(p,BasicFileAttributes.class,LinkOption.NOFOLLOW_LINKS);
                if (a.isDirectory()) continue;
                if (!a.isRegularFile()) throw new IOException("Use a completed run folder with regular local files");
                String rel=root.relativize(p).toString();
                md.update((rel+"\0"+a.size()+"\0"+a.lastModifiedTime()+"\0").getBytes(UTF_8));
                if (rel.toLowerCase(Locale.ROOT).endsWith(".xml")) md.update(hash(p).getBytes(UTF_8));
            }
        }
        return HexFormat.of().formatHex(md.digest());
    }

    static long inspect(Path bam) throws IOException {
        long count=0;
        var factory=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT)
                .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS);
        try (SamReader reads=factory.open(bam)) {
            if (reads.type()!=SamReader.Type.BAM_TYPE) throw new IOException("Expected a BAM from i2b");
            for (var r : reads) {
                if (!r.getReadUnmappedFlag() || r.getReadLength()==0 || r.getReadGroup()==null
                        || r.getReadLength()!=r.getBaseQualities().length)
                    throw new IOException("Check i2b read groups, filter and cycle settings");
                count++;
            }
        } catch (RuntimeException e) {
            throw new IOException("Check i2b BAM integrity, run metadata and read groups");
        }
        return count;
    }

    void decode(Path input, Path sheet, BambiBarcode.Settings s, Path cram) throws Exception {
        var args=new ArrayList<>(List.of("decode","-i",input.toString(),"-b",sheet.toString(),
                "-o",cram.toString(),"--output-fmt","cram",
                "--max-no-calls",Integer.toString(s.maxNoCalls()),
                "--max-mismatches",Integer.toString(s.maxMismatches()),
                "--min-mismatch-delta",Integer.toString(s.minMismatchDelta())));
        if (s.convertLowQuality()) {
            args.add("--convert-low-quality");
            args.add("--max-low-quality-to-convert");
            args.add(Integer.toString(s.maxLowQuality()));
        }
        invoke(args,null);
        if (!Files.isRegularFile(cram,LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Missing upstream CRAM. Check the input read groups and barcode sheet");
    }
}
