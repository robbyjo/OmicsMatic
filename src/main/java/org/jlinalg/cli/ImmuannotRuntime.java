/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

import static org.jlinalg.cli.FollowupSupport.hash;

/** Runs the unmodified P247 release with its matched human allele reference bundle. */
final class ImmuannotRuntime {
    private ImmuannotRuntime() {}

    static final String INVENTORY="ce4fe46775fe6b8bcbbd38a8da6daab9180439ec4bfffc1d72cd277e187a922c";
    private static final Pattern CONTIG=Pattern.compile("[A-Za-z0-9_][A-Za-z0-9_:#.|+-]*");
    private static final String DNA="ACGTRYSWKMBDHVNacgtryswkmbdhvn";

    static Path check(String configured) throws IOException {
        if (configured==null || configured.isBlank() || !Files.isDirectory(Path.of(configured)))
            throw new ImmuannotCli.Unavailable("Supply --runtime DIR from install_immuannot.py.");
        if (!System.getProperty("os.name").equals("Linux")
                || !Set.of("amd64","x86_64").contains(System.getProperty("os.arch")))
            throw new ImmuannotCli.Unavailable("Use Linux x86-64 for the pinned assembly annotation workflow.");
        for (String cmd:List.of("bash","python3","getopt","gzip","zcat","tr","cat","rm","mkdir","dirname","date"))
            if (!Files.isExecutable(Path.of("/usr/bin",cmd)) && !Files.isExecutable(Path.of("/bin",cmd)))
                throw new ImmuannotCli.Unavailable("Missing "+cmd+" in /usr/bin or /bin. Install the required system tools.");
        Path root=Path.of(configured).toRealPath();
        Path manifest=root.resolve("SHA256SUMS");
        if (!Files.isRegularFile(manifest,LinkOption.NOFOLLOW_LINKS))
            throw new ImmuannotCli.Unavailable("Missing SHA256SUMS. Reinstall the private runtime.");
        if (!INVENTORY.equals(hash(manifest)))
            throw new IOException("Unexpected Immuannot inventory. Install revision e8da19c with Data-2024Feb02.");
        Set<Path> expected=new HashSet<>();
        expected.add(manifest);
        for (String line:Files.readAllLines(manifest)) {
            Path p=root.resolve(line.substring(66));
            if (!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS) || !Files.isReadable(p))
                throw new ImmuannotCli.Unavailable("Missing component "+line.substring(66)+". Reinstall the complete bundle.");
            if (!p.toRealPath().equals(p) || !hash(p).equals(line.substring(0,64)))
                throw new IOException("Immuannot component changed. Reinstall "+line.substring(66)+" from the pinned archives.");
            expected.add(p);
        }
        try (var paths=Files.walk(root)) {
            if (expected.size()!=86 || paths.anyMatch(p->!Files.isDirectory(p,LinkOption.NOFOLLOW_LINKS) && !expected.contains(p)))
                throw new IOException("Unexpected file or symlink in the runtime. Use a dedicated, clean installation.");
        }
        if (!Files.isExecutable(root.resolve("bin/minimap2")))
            throw new ImmuannotCli.Unavailable("Check execute permission on bin/minimap2 and its filesystem.");
        return root;
    }

    // Read unwrapped whole-chromosome FASTA without constructing a whole-line String.
    static Map<String,Long> assembly(Path fasta) throws IOException {
        Map<String,Long> lengths=new LinkedHashMap<>();
        try (var raw=new BufferedInputStream(Files.newInputStream(fasta))) {
            raw.mark(2);
            boolean gz=raw.read()==31 && raw.read()==139;
            raw.reset();
            try (InputStream stream=gz ? new RepeatGzip(raw,()->{}) : raw) {
                byte[] bytes=new byte[65536];
                boolean start=true, header=false, cr=false;
                StringBuilder title=new StringBuilder();
                String name=null;
                long bases=0;
                int n;
                while ((n=stream.read(bytes))!=-1) {
                    for (int k=0;k<n;k++) {
                        int b=bytes[k]&255;
                        if (cr && b!='\n') throw new IOException("Expected LF or CRLF in assembly FASTA.");
                        cr=b=='\r';
                        if (cr) continue;
                        if (b=='\n') {
                            if (header) {
                                name=title.toString().split("[ \t]",2)[0];
                                if (!CONTIG.matcher(name).matches() || lengths.containsKey(name))
                                    throw new IOException("Use distinct simple contig identifiers in the assembly.");
                                header=false;
                            }
                            start=true;
                        } else if (start && b=='>') {
                            if (name!=null) {
                                if (bases==0) throw new IOException("Empty FASTA contig. Check assembly completeness.");
                                lengths.put(name,bases);
                            }
                            bases=0;
                            title.setLength(0);
                            header=true;
                            start=false;
                        } else if (header) {
                            if (title.length()>=16384 || b>126 || (b<32 && b!='\t'))
                                throw new IOException("Use printable FASTA titles up to 16384 bytes.");
                            title.append((char)b);
                        } else {
                            if (name==null || DNA.indexOf(b)<0) throw new IOException("Expected FASTA with IUPAC DNA bases.");
                            start=false;
                            bases++;
                        }
                    }
                }
                if (cr || name==null || header || bases==0)
                    throw new IOException("Missing or incomplete contig. Supply a nonempty assembly FASTA.");
                lengths.put(name,bases);
            }
        }
        return lengths;
    }

    static final String ORIGINAL="8890cf2eba1eebee2c05288dac931fd28c42d3850ecb05a4007d66620ff302ea";
    static final String REPAIRED="869ca84723477ce6ef9b9d8f11b029557aa09043070114213683bcd82691f46c";

    private static String digest(byte[] data) {
        try {
            return HexFormat.of().formatHex(java.security.MessageDigest.getInstance("SHA-256").digest(data));
        } catch (java.security.NoSuchAlgorithmException impossible) {
            throw new IllegalStateException(impossible);
        }
    }

    // e8da19c splits each tab field at '='. Line 41128 of this specific release
    // joins two pairs of fields with spaces. Never rewrite the installed archive.
    static void stageReference(Path root, Path temporary) throws IOException {
        Files.createDirectory(temporary);
        try (var members=Files.list(root)) {
            for (var p:members.toList()) {
                if (!p.getFileName().toString().equals("alleles.csv.gz"))
                    Files.createSymbolicLink(temporary.resolve(p.getFileName()),p);
            }
        }
        byte[] data;
        try (var stream=new RepeatGzip(Files.newInputStream(root.resolve("alleles.csv.gz")),()->{})) {
            data=stream.readNBytes(15693767);
        }
        if (!ORIGINAL.equals(digest(data))) throw new IOException("Unexpected Immuannot allele table. Check Data-2024Feb02.");
        int start=data.length-2;
        while (start>=0 && data[start]!='\n') start--;
        start++;
        String row=new String(data,start,data.length-start,java.nio.charset.StandardCharsets.US_ASCII);
        if (!row.contains("\tID=HLA00895x\t")) throw new IOException("Unexpected supplemental allele record.");
        for (String boundary:List.of(" type=gene\t"," stopCodon=TGA:6974..6976\t")) {
            int index=row.indexOf(boundary);
            if (index<0 || index!=row.lastIndexOf(boundary))
                throw new IOException("Unexpected Immuannot field separator.");
            data[start+index]='\t';
        }
        if (!REPAIRED.equals(digest(data))) throw new IOException("Unexpected temporary reference checksum.");
        try (var out=new java.util.zip.GZIPOutputStream(Files.newOutputStream(
                temporary.resolve("alleles.csv.gz"),StandardOpenOption.CREATE_NEW))) {
            out.write(data);
        }
    }

    private static void checkedStream(Path file) throws IOException {
        if (!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Missing "+file.getFileName()+". Inspect the upstream log.");
        try (var in=new RepeatGzip(Files.newInputStream(file),()->{})) {
            in.transferTo(OutputStream.nullOutputStream());
        }
    }

    static int inspect(Path path, Map<String,Long> lengths) throws IOException {
        var inventory=new HashSet<String>();
        int genes=0, transcripts=0;
        try (var in=new BufferedReader(new InputStreamReader(
                new RepeatGzip(Files.newInputStream(path),()->{}),java.nio.charset.StandardCharsets.UTF_8))) {
            if (!"## format: gtf".equals(in.readLine())) throw new IOException("Missing Immuannot GTF header.");
            String line;
            while ((line=in.readLine())!=null) {
                if (line.startsWith("## gene (copy num")) {
                    int colon=line.indexOf(':');
                    if (colon<0) throw new IOException("Missing gene inventory.");
                    for (String gene:line.substring(colon+1).split(",")) {
                        if (gene.isBlank() || !inventory.add(gene.trim()))
                            throw new IOException("Empty or repeated gene in the copy-count inventory.");
                    }
                }
                if (line.startsWith("#")) continue;
                String[] f=line.split("\t",-1);
                if (f.length!=9 || !lengths.containsKey(f[0]))
                    throw new IOException("Invalid GTF feature or contig identifier.");
                long first=Long.parseLong(f[3]), last=Long.parseLong(f[4]);
                if (first<1 || last<first || last>lengths.get(f[0]))
                    throw new IOException("GTF feature outside the assembly coordinates. Inspect the original index and contig.");
                if (f[2].equals("gene")) genes++;
                if (f[2].equals("transcript")) transcripts++;
            }
        }
        if (inventory.size()!=65 || genes!=transcripts)
            throw new IOException("Incomplete Immuannot annotation. Check gene and transcript counts and the runtime log.");
        return transcripts;
    }

    static int execute(Path root, Path assembly, Path dir, int hap, int seconds) throws IOException,InterruptedException {
        Map<String,Long> lengths=assembly(assembly);
        Path temp=Files.createTempDirectory(dir,".assembly-");
        Path log=dir.resolve("hap"+hap+".log");
        try {
            Files.createSymbolicLink(temp.resolve("app"),root);
            stageReference(root.resolve("reference"),temp.resolve("reference"));
            boolean gzip;
            try (var input=Files.newInputStream(assembly)) {
                gzip=input.read()==31 && input.read()==139;
            }
            String filename=gzip ? "assembly.fa.gz":"assembly.fa";
            Files.createSymbolicLink(temp.resolve(filename),assembly);
            var pb=new ProcessBuilder("/bin/bash","app/scripts/immuannot.sh","-c",filename,
                    "-r","reference","-o","annotation","-t","1");
            pb.directory(temp.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
            var env=pb.environment();
            // Every nested bash must propagate upstream failures, including pipelines ending in gzip.
            env.clear();
            env.putAll(Map.of("PATH","./app/bin:/usr/bin:/bin","LC_ALL","C","SHELLOPTS","errexit:pipefail",
                    "OMP_NUM_THREADS","1","HOME",temp.toString(),"TMPDIR",temp.toString(),
                    "PYTHONDONTWRITEBYTECODE","1","PYTHONHASHSEED","0"));
            Process proc=pb.start();
            try {
                proc.getOutputStream().close();
                if (!proc.waitFor(seconds,TimeUnit.SECONDS))
                    throw new IOException("Immuannot exceeded --timeout. Review "+log.getFileName()+" and resource limits.");
                if (proc.exitValue()!=0) {
                    try (var lines=Files.lines(log)) {
                        if (lines.anyMatch(s->s.contains("command not found") || s.contains("ModuleNotFoundError")
                                || s.contains("error while loading shared libraries")))
                            throw new ImmuannotCli.Unavailable("Missing dependency. Check "+log.getFileName()+" and install the required runtime.");
                    }
                    throw new IOException("Immuannot exited "+proc.exitValue()+". Inspect "+log.getFileName()+".");
                }
            } finally {
                if (proc.isAlive()) {
                    var children=OwnedProcesses.descendants(proc).toList();
                    proc.destroyForcibly();
                    children.forEach(ProcessHandle::destroyForcibly);
                    proc.waitFor();
                }
            }
            try (var lines=Files.lines(log)) {
                if (lines.anyMatch(s->s.contains("Traceback (most recent call last)") || s.startsWith("ERROR:") || s.startsWith("[ERROR]")))
                    throw new IOException("Immuannot reported an error. Check "+log.getFileName()+".");
            }
            for (String name:List.of("mm2.ipd.gen.paf.gz","mm2.ipd.cds.paf.gz","mm2.c4.exon.paf.gz"))
                checkedStream(temp.resolve("annotation").resolve(name));
            Path gtf=temp.resolve("annotation.gtf.gz");
            int count=inspect(gtf,lengths);
            Files.move(gtf,dir.resolve("hap"+hap+".gtf.gz"));
            return count;
        } finally {
            // No link traversal. Source files and installed components are outside this directory.
            try (var files=Files.walk(temp)) {
                for (Path p:files.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
            }
        }
    }
}
