/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Bound private builds, index receipts and input identities. */
final class PanGenieRun {
    final Map<String,String> options;
    final Path dir, root, output;
    final Map<String,Object> manifest;
    final List<String> warnings;
    private final int timeout;
    private final List<AnalysisFileSupport.Pin> inputs = new ArrayList<>();
    private final Map<String,String> hashes = new LinkedHashMap<>();
    private final List<List<String>> commands = new ArrayList<>();

    PanGenieRun(Map<String,String> options,Path root,Path dir,Path output,
                Map<String,Object> manifest,List<String> warnings) {
        this.options=options;
        this.root=root;
        this.dir=dir;
        this.output=output;
        this.manifest=manifest;
        this.warnings=warnings;
        timeout=FollowupSupport.integer(options,"timeout",86400,1,Integer.MAX_VALUE);
        manifest.put("source_sha256",hashes);
        manifest.put("commands",commands);
    }

    String required(String key) { return FollowupSupport.required(options,key); }

    AnalysisFileSupport.Pin track(String key,Path file) throws IOException {
        var p=AnalysisFileSupport.Pin.read(file.toAbsolutePath().normalize());
        inputs.add(p);
        hashes.put(key,p.sha256());
        return p;
    }

    Path file(String key) throws IOException { return track(key,Path.of(required(key))).path(); }

    void verify() throws IOException {
        for (var pin:inputs) {
            pin.check();
            if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("Input or runtime changed");
        }
    }

    private Path program(String name) throws IOException {
        for (String part:System.getenv().getOrDefault("PATH","").split(File.pathSeparator)) {
            Path p=Path.of(part).resolve(name);
            if (p.isAbsolute() && Files.isRegularFile(p) && Files.isExecutable(p)) return track(name,p).path();
        }
        throw new VariantScoreAnalysis.Unavailable("Install "+name+" on PATH when permitted");
    }

    void utility(String name,String log,String... args) throws IOException,InterruptedException {
        List<String> cmd=new ArrayList<>();
        cmd.add(program(name).toString());
        cmd.addAll(List.of(args));
        commands.add(cmd);
        CropSvCli.execute(cmd,dir,root.resolve(log+".log"),timeout,false);
    }

    static String archive(String release) throws IOException {
        return switch (release) {
            case "2.1.0" -> "048a69db6a3027e208d16e385b445f514c6f709a58aaebb221980024fb20664c";
            case "3.0.2" -> "d1834e40e3e1d276566a3f86e08a1b5e1558f89c3ffe1dce3c78752aa4240929";
            default -> throw new IOException("Select --release 2.1.0 or 3.0.2");
        };
    }

    Path runtime(String release) throws IOException {
        String distribution=archive(release);
        if (!options.containsKey("runtime"))
            throw new VariantScoreAnalysis.Unavailable("Supply --runtime from prepare.py");
        Path home=Path.of(required("runtime")).toAbsolutePath().normalize();
        Path receipt=track("runtime",home.resolve("runtime.tsv")).path();
        var lines=Files.readAllLines(receipt);
        if (lines.isEmpty() || !lines.get(0).equals("PanGenie\t"+release+"\t"+distribution))
            throw new IOException("Runtime receipt and requested release differ");
        var names=new HashSet<>(List.of("libPanGenieLib.so","PanGenie"));
        if (release.equals("3.0.2")) names.add("PanGenie-index");
        for (String line:lines.subList(1,lines.size())) {
            String[] f=line.split("\t",-1);
            if (f.length!=2 || !names.remove(f[1])) throw new IOException("Invalid runtime receipt");
            var pin=track(f[1],home.resolve(f[1]));
            if (!f[0].equals(pin.sha256())) throw new IOException("Changed runtime file "+f[1]);
            if (!f[1].endsWith(".so") && !Files.isExecutable(pin.path()))
                throw new VariantScoreAnalysis.Unavailable("Restore executable permissions for "+f[1]);
        }
        if (!names.isEmpty()) throw new IOException("Incomplete runtime receipt");
        manifest.put("release",release);
        manifest.put("distribution_sha256",distribution);
        return home;
    }

    void execute(List<String> args,String label) throws IOException,InterruptedException {
        Path timer=Path.of("/usr/bin/time");
        if (!Files.isExecutable(timer)) throw new VariantScoreAnalysis.Unavailable("Install GNU time at /usr/bin/time");
        track("GNU_time",timer);
        var cmd=new ArrayList<>(List.of(timer.toString(),"-f","%e\\t%M","-o","usage.txt"));
        cmd.addAll(args);
        commands.add(cmd);
        Path log=root.resolve(label+".log");
        CropSvCli.execute(cmd,dir,log,timeout,false);
        boolean finished=false;
        try (var reader=Files.newBufferedReader(log)) {
            for (String s;(s=reader.readLine())!=null;) {
                if (s.startsWith("total wallclock time:")) finished=true;
                if (s.startsWith("Warning:") || s.startsWith("WARNING")) {
                    if (warnings.size()<25) warnings.add("Upstream "+s);
                }
            }
        }
        if (!finished) throw new IOException("PanGenie did not report completion. Review "+label+".log");
        String time=Files.readString(dir.resolve("usage.txt")).strip();
        if (!time.matches("[0-9]+(?:\\.[0-9]+)?\t[0-9]+")) throw new IOException("Check GNU time output");
        Files.writeString(output.resolve("resources.tsv"),"step\twall_seconds\tpeak_rss_kib\n"+label+"\t"+time+"\n");
    }

    private static final String INDEX_HEADER="PanGenie-index\t3.0.2\t";
    private static boolean allowed(String name) {
        return name.equals("panel_path_segments.fasta") || name.equals("panel_UniqueKmersMap.cereal")
                || name.matches("panel_[A-Za-z0-9_][A-Za-z0-9_.-]*_(Graph\\.cereal|kmers\\.tsv\\.gz)");
    }

    void saveIndex(PanGeniePanel.Panel panel) throws IOException {
        var files=new TreeSet<String>();
        try (var items=Files.list(dir)) {
            items.map(p->p.getFileName().toString()).filter(PanGenieRun::allowed).forEach(files::add);
        }
        checkFiles(files);
        var lines=new ArrayList<String>();
        lines.add(INDEX_HEADER+hashes.get("runtime")+"\t"+panel.digest()+"\t"+panel.records()+"\t"+panelKey());
        for (String f:files) {
            Path path=dir.resolve(f);
            if (!Files.isRegularFile(path,LinkOption.NOFOLLOW_LINKS) || Files.size(path)==0)
                throw new IOException("Incomplete index file "+f);
            lines.add(FollowupSupport.hash(path)+"\t"+f);
            Files.move(path,output.resolve(f));
        }
        Files.write(output.resolve("index.tsv"),lines);
    }

    private static void checkFiles(Set<String> files) throws IOException {
        if (!files.containsAll(List.of("panel_path_segments.fasta","panel_UniqueKmersMap.cereal"))
                || files.stream().noneMatch(n->n.endsWith("_Graph.cereal"))) throw new IOException("Incomplete index");
        for (String f:files) if (f.endsWith("_Graph.cereal") && !files.contains(f.replace("_Graph.cereal","_kmers.tsv.gz")))
            throw new IOException("Missing chromosome k-mer table");
    }

    String panelKey() { return hashes.get("reference")+"-"+hashes.get("panel"); }

    record Index(PanGeniePanel.Panel panel,String key) {}

    Index loadIndex() throws IOException {
        Path folder=Path.of(required("index"));
        var lines=Files.readAllLines(track("index",folder.resolve("index.tsv")).path());
        if (lines.isEmpty() || !lines.get(0).startsWith(INDEX_HEADER))
            throw new IOException("Use a trusted index from pangenie index");
        String[] first=lines.get(0).split("\t",-1);
        if (first.length!=6 || !first[2].equals(hashes.get("runtime")) || !first[3].matches("[a-f0-9]{64}")
                || !first[5].matches("[a-f0-9]{64}-[a-f0-9]{64}") || Long.parseLong(first[4])<=0)
            throw new IOException("Use the same runtime and index receipt");
        var files=new HashSet<String>();
        for (String s:lines.subList(1,lines.size())) {
            String[] f=s.split("\t",-1);
            if (f.length!=2 || !allowed(f[1]) || !files.add(f[1])) throw new IOException("Invalid index member");
            var pin=track(f[1],folder.resolve(f[1]));
            if (!pin.sha256().equals(f[0])) throw new IOException("Changed index file "+f[1]);
            Files.createSymbolicLink(dir.resolve(f[1]),pin.path());
        }
        checkFiles(files);
        return new Index(new PanGeniePanel.Panel(first[3],Long.parseLong(first[4])),first[5]);
    }
}
