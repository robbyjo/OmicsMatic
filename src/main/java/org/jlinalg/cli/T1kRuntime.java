/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

import static org.jlinalg.cli.FollowupSupport.hash;

/** Original T1K 1.0.5-r199 paired-end presets. All arguments seen by Perl are fixed names. */
final class T1kRuntime {
    private T1kRuntime() {}

    static final Map<String,String> COMPONENTS = Map.of(
            "run-t1k","43a021c0a5794fe088814edfb38010760d3137ce4fb05c7b2fac4e59d1fb7d68",
            "fastq-extractor","3a2eea18919f7a10ed6b08875b4255a248a1c76137086d4534b0b7fec19e4054",
            "genotyper","b37fc312cf19e7429d2aba13838af3b78af96423f8c0846a2b93527886523c57",
            "analyzer","51ee8bfa1fff2a8e911f692e00a38eb57e7f33833fe430a71a414cd677c33ea3");

    private static final Pattern ID = Pattern.compile(">([A-Za-z0-9_.-]+)\\*[0-9][A-Za-z0-9:]*");
    private static final Pattern SEQ = Pattern.compile("[ACGTN]+");

    static Set<String> reference(Path file, String panel) throws IOException {
        if (!Set.of("hla","kir").contains(panel)) throw new IllegalArgumentException("Choose --panel hla or kir.");
        Set<String> genes=new TreeSet<>(), names=new HashSet<>();
        try (var reader=Files.newBufferedReader(file)) {
            String header;
            while ((header=reader.readLine())!=null) {
                String[] fields=header.split("\\s+");
                if (fields.length<4 || fields[0].length()>256)
                    throw new IOException("Expected a T1K DNA FASTA header with exon count and coordinates.");
                var match=ID.matcher(fields[0]);
                if (!match.matches() || !names.add(fields[0]))
                    throw new IOException("Invalid or duplicate reference allele at record "+(names.size()+1)+".");
                String gene=match.group(1);
                if (panel.equals("kir") ? !gene.startsWith("KIR") :
                        !gene.startsWith("HLA-") && !Set.of("MICA","MICB","TAP1","TAP2").contains(gene))
                    throw new IOException("Reference gene does not match --panel "+panel+".");
                genes.add(gene);
                String bases=reader.readLine();
                if (bases==null || bases.length()>100000 || !SEQ.matcher(bases).matches())
                    throw new IOException("Expected one uppercase ACGTN line per T1K reference allele, up to 100000 bases.");
                int exons=Integer.parseInt(fields[1]);
                if (exons<1 || exons>100 || fields.length!=2+exons*2)
                    throw new IOException("Expected one coordinate pair per exon for "+fields[0]+".");
                int previous=-1;
                for (int i=2;i<fields.length;i+=2) {
                    int start=Integer.parseInt(fields[i]), end=Integer.parseInt(fields[i+1]);
                    if (start<=previous || start>end || end>=bases.length())
                        throw new IOException("Invalid exon coordinates for "+fields[0]+". Check the original DNA index and use a verified reference.");
                    previous=end;
                }
            }
        }
        if (genes.isEmpty()) throw new IOException("Empty T1K reference. Supply an indexed DNA FASTA.");
        return genes;
    }

    static Path runtime(String value) throws IOException {
        if (value==null || value.isBlank() || !Files.isDirectory(Path.of(value)))
            throw new T1kCli.Unavailable("Supply --runtime DIR from install_t1k.py.");
        if (!System.getProperty("os.name").equals("Linux") ||
                !Set.of("amd64","x86_64").contains(System.getProperty("os.arch")) ||
                !Files.isExecutable(Path.of("/usr/bin/perl")))
            throw new T1kCli.Unavailable("Use Linux x86-64 with /usr/bin/perl and the pinned runtime.");
        Path bin=Path.of(value).toRealPath();
        // The original Perl wrapper internally joins its own binary directory with shell commands.
        if (!bin.toString().matches("/[A-Za-z0-9._/-]+"))
            throw new IOException("Use a private runtime path with only letters, digits, slash, dot, hyphen or underscore.");
        for (var e:COMPONENTS.entrySet()) {
            Path exe=bin.resolve(e.getKey());
            if (!Files.isRegularFile(exe,LinkOption.NOFOLLOW_LINKS) || !Files.isExecutable(exe))
                throw new T1kCli.Unavailable("Missing executable "+e.getKey()+". Install all four components together.");
            if (!hash(exe).equals(e.getValue()))
                throw new IOException("Unexpected T1K checksum for "+e.getKey()+". Reinstall the pinned 1.0.5 build.");
        }
        return bin;
    }

    static List<String> arguments(String panel) {
        List<String> args=new ArrayList<>(List.of("-1","r1.fq","-2","r2.fq","-f","reference.fa",
                "-o","t1k","-t","1","--preset",panel+"-wgs"));
        if (panel.equals("hla")) args.addAll(List.of("--alleleDigitUnits","15","--alleleDelimiter",":"));
        else if (!panel.equals("kir")) throw new IllegalArgumentException("Unknown T1K panel.");
        return args;
    }

    static void execute(Path dir, Path bin, String panel, Map<String,Path> in,
                        Set<String> expected, int seconds) throws IOException, InterruptedException {
        Path temp=Files.createTempDirectory(dir,".paired-");
        Path log=dir.resolve("t1k.log");
        try {
            Files.createSymbolicLink(temp.resolve("r1.fq"),in.get("read1"));
            Files.createSymbolicLink(temp.resolve("r2.fq"),in.get("read2"));
            Files.createSymbolicLink(temp.resolve("reference.fa"),in.get("reference"));
            List<String> cmd=new ArrayList<>(List.of("/usr/bin/perl",bin.resolve("run-t1k").toString()));
            cmd.addAll(arguments(panel));
            ProcessBuilder builder=new ProcessBuilder(cmd).directory(temp.toFile())
                    .redirectErrorStream(true).redirectOutput(log.toFile());
            builder.environment().clear();
            builder.environment().putAll(Map.of("PATH","/usr/bin:/bin","LC_ALL","C","OMP_NUM_THREADS","1",
                    "TMPDIR",temp.toString(),"HOME",temp.toString()));
            Process process=builder.start();
            try {
                process.getOutputStream().close();
                if (!process.waitFor(seconds,TimeUnit.SECONDS))
                    throw new IOException("T1K exceeded --timeout. Inspect t1k.log and recheck resources.");
                if (process.exitValue()!=0) {
                    try (var lines=Files.lines(log)) {
                        if (lines.anyMatch(s->s.contains("error while loading shared libraries") ||
                                s.contains("cannot open shared object file") || s.contains("Can't locate ")))
                            throw new T1kCli.Unavailable("Missing T1K dependency. Inspect t1k.log and check Perl, libgcc, libstdc++ and zlib.");
                    }
                    throw new IOException("Upstream T1K exited "+process.exitValue()+". Inspect t1k.log.");
                }
            } finally {
                if (process.isAlive()) {
                    OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                    process.destroyForcibly();
                    process.waitFor();
                }
            }
            runtime(bin.toString());
            for (String file:List.of("t1k_genotype.tsv","t1k_allele.tsv")) {
                Path path=temp.resolve(file);
                if (!Files.isRegularFile(path,LinkOption.NOFOLLOW_LINKS))
                    throw new IOException("Missing "+file+". Inspect t1k.log.");
            }
            Path result=temp.resolve("t1k_genotype.tsv");
            try (var stream=Files.lines(result)) {
                Set<String> genes=new HashSet<>();
                stream.forEach(line->genes.add(line.split("\t",2)[0]));
                if (!genes.equals(expected))
                    throw new IOException("Incomplete T1K genotype table. Inspect reference genes and t1k.log.");
            }
            for (String file:List.of("t1k_genotype.tsv","t1k_allele.tsv"))
                Files.move(temp.resolve(file),dir.resolve(file));
        } finally {
            // The temporary directory contains only this invocation's staged links and generated files.
            try (var files=Files.list(temp)) {
                for (Path p:files.toList()) Files.delete(p);
            }
            Files.delete(temp);
        }
    }
}
