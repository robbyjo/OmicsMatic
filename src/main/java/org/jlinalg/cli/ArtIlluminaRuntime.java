/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

import static org.jlinalg.cli.FollowupSupport.hash;

/** Executes the 15 one-fold replicates per phased human assembly from P247. */
final class ArtIlluminaRuntime {
    private ArtIlluminaRuntime() {}

    static final class Unavailable extends IOException {
        private static final long serialVersionUID=1L;
        Unavailable(String message) { super(message); }
    }
    static final String WINDOWS="f93b8adfa8769e25d1de6f8947548300d86c5cb2fb7ae9b059d8dedef656c7b6";
    static final String LINUX="279c6dfbde61500df632cd7970b3bd6ea6b02b69d35d15970019ab09eb55d6df";
    static final String LICENSE="8ceb4b9ee5adedde47b31e975c1d90c73ad27b6b165a1dcd80c7c545eb65b903";
    static final String VERSION="Q Version 2.5.8 (June 7, 2016)";
    static final String INSTALL="Use install_art_illumina.py on Windows or Linux x86-64 if permitted.";
    static final List<String> PROFILE=List.of("-q","-ss","HS25","-m","500","-s","20","-l","150","-f","1","-na");

    static Path check(String root) throws IOException {
        boolean win=File.separatorChar=='\\';
        if ((!win && !System.getProperty("os.name","").equals("Linux"))
                || !Set.of("amd64","x86_64").contains(System.getProperty("os.arch","").toLowerCase(Locale.ROOT)))
            throw new Unavailable("Unsupported platform. "+INSTALL);
        if (root==null || root.isBlank()) throw new Unavailable("Supply --runtime DIR. "+INSTALL);
        Path dir=Path.of(root);
        Path bin=dir.resolve(win?"art_illumina.exe":"art_illumina");
        Path license=dir.resolve("GPLv3.txt");
        if (!Files.isRegularFile(bin) || !Files.isExecutable(bin) || !Files.isReadable(license))
            throw new Unavailable("Missing or inaccessible ART executable or GPLv3.txt. "+INSTALL);
        if (!hash(bin).equals(win?WINDOWS:LINUX) || !hash(license).equals(LICENSE))
            throw new IOException("Unexpected runtime digest. Reinstall the pinned ART Illumina 2.5.8 bundle.");
        return bin.toRealPath();
    }

    static String prefix(ArtIlluminaSeeds.Run r) {
        return String.format(Locale.ROOT,"h%d_r%02d_",r.hap(),r.replicate());
    }

    static List<String> command(Path bin, ArtIlluminaSeeds.Run r) {
        List<String> args=new ArrayList<>();
        args.add(bin.toString());
        args.addAll(PROFILE);
        args.addAll(List.of("-rs",Integer.toString(r.seed()),"-i","hap"+r.hap()+".fa","-o",prefix(r)));
        return args;
    }

    static long stage(Path source,Path target,String sample,int hap,List<String> warnings) throws IOException {
        try (var input=new BufferedInputStream(Files.newInputStream(source))) {
            input.mark(2);
            boolean gzip=input.read()==31 && input.read()==139;
            input.reset();
            try (InputStream in=gzip?new RepeatGzip(input,()->{}):input;
                 var out=Files.newOutputStream(target,StandardOpenOption.CREATE_NEW)) {
                in.transferTo(out);
            }
        }
        var lengths=ImmuannotRuntime.assembly(target);
        boolean unmarked=false;
        long total=0;
        for (var rec:lengths.entrySet()) {
            String id=rec.getKey();
            if (id.length()>250) throw new IOException("ART truncates identifiers beyond 250 characters. Check FASTA titles.");
            if (id.matches("(?:HG|NA)[0-9]+#[12]#.*")) {
                if (!id.startsWith(sample+"#"+hap+"#"))
                    throw new IOException("Inconsistent HPRC sample or phase tag. Check --sample and --hap"+hap+".");
            } else unmarked=true;
            total=Math.addExact(total,rec.getValue());
        }
        if (unmarked) warnings.add("PHASE CHECK. Verify --hap"+hap+" belongs to "+sample+
                " and is phased correctly. Some contig names lack an HPRC sample and phase tag.");
        if (lengths.values().stream().anyMatch(n->n<500))
            warnings.add("SHORT CONTIG. Review haplotype "+hap+" simulation logs. Short sequences may produce no reads.");
        return total;
    }

    static void verifyLog(Path path,int seed) throws IOException {
        boolean version=false,paired=false,correct=false;
        try (var lines=Files.newBufferedReader(path,StandardCharsets.UTF_8)) {
            String line;
            while ((line=lines.readLine())!=null) {
                String v=line.strip();
                if (v.contains(VERSION)) version=true;
                if (v.equals("Paired-end sequencing simulation")) paired=true;
                if (v.equals("The random seed for the run: "+seed)) correct=true;
                if (v.startsWith("Can not open") || v.startsWith("Fatal Error") || v.startsWith("Error:"))
                    throw new IOException("ART reported an error. Check "+path.getFileName()+" and available storage.");
            }
        }
        if (!(version && paired && correct))
            throw new IOException("ART did not confirm the release, paired mode and expected seed. Check "+path.getFileName()+".");
    }

    static ArtIlluminaReads.Stats run(Path bin,Path dir,Path log,ArtIlluminaSeeds.Run r,int timeout)
            throws IOException,InterruptedException {
        ProcessBuilder pb=new ProcessBuilder(command(bin,r)).directory(dir.toFile()).redirectErrorStream(true)
                .redirectOutput(log.toFile());
        pb.environment().put("LC_ALL","C");
        pb.environment().remove("GSL_RNG_SEED");
        pb.environment().remove("GSL_RNG_TYPE");
        Process p;
        try { p=pb.start(); }
        catch(IOException e) { throw new Unavailable("Cannot launch ART. Check system policy and execute permissions. "+INSTALL); }
        try {
            p.getOutputStream().close();
            if (!p.waitFor(timeout,TimeUnit.SECONDS))
                throw new IOException("ART exceeded --timeout. Inspect "+log.getFileName()+" and available resources.");
            if (p.exitValue()!=0) throw new IOException("ART exited "+p.exitValue()+". Inspect "+log.getFileName()+".");
        } finally {
            // Both supported executables are standalone, with no shell or helper process.
            if (p.isAlive()) p.destroyForcibly().waitFor();
        }
        verifyLog(log,r.seed());
        return ArtIlluminaReads.check(dir.resolve(prefix(r)+"1.fq"),dir.resolve(prefix(r)+"2.fq"));
    }
}
