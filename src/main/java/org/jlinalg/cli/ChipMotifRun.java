/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Pin inputs and private MEME Suite executables for retrospective comparisons. */
final class ChipMotifRun {
    final Map<String,String> options;
    final Path dir, root, output;
    final Map<String,Object> manifest;
    final List<String> warnings;
    private final int timeout;
    private final List<AnalysisFileSupport.Pin> inputs = new ArrayList<>();
    private final Map<String,String> hashes = new LinkedHashMap<>();
    private final List<List<String>> commands = new ArrayList<>();

    ChipMotifRun(Map<String,String> options,Path root,Path dir,Path output,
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

    private Path runtime(boolean modern) throws IOException {
        if (!options.containsKey("runtime") || !System.getProperty("os.name","").equals("Linux"))
            throw new VariantScoreAnalysis.Unavailable("Use --runtime on Linux with an authorized private installation");
        Path home=Path.of(required("runtime")).toAbsolutePath().normalize();
        String version=modern ? "5.5.4" : "4.12.0";
        String archive=modern ? "cda6011c2b855bf2563c4e7a2c255e11e99b5b6e5e73736ff008942507580153"
                             : "49ff80f842b59d328588acfcd1d15bf94c55fed661d22b0f95f37430cc363a06";
        var expected=new HashSet<>(modern ? List.of("streme") :
                List.of("meme-chip","dreme","meme","fasta-get-markov","centrimo","tomtom","spamo","fimo"));
        var receipt=track("runtime",home.resolve("runtime.tsv"));
        var lines=Files.readAllLines(receipt.path());
        if (lines.size()!=expected.size()+1 || !lines.get(0).equals("MEME\t"+version+"\t"+archive))
            throw new IOException("Mismatched private runtime receipt for "+version);
        for (String row:lines.subList(1,lines.size())) {
            String[] entry=row.split("\t",-1);
            if (entry.length!=2 || !entry[0].startsWith("bin/") || !expected.remove(entry[0].substring(4)))
                throw new IOException("Unexpected executable in runtime receipt");
            Path binary=home.resolve(entry[0]);
            if (!Files.isExecutable(binary))
                throw new VariantScoreAnalysis.Unavailable("Restore executable "+entry[0]);
            if (!binary.toRealPath().startsWith(home.toRealPath()) ||
                    !track(entry[0],binary).sha256().equals(entry[1]))
                throw new IOException("Runtime mismatch for "+entry[0]);
        }
        manifest.put("suite_version",version);
        manifest.put("suite_archive_sha256",archive);
        return home.resolve("bin");
    }

    static long checkFasta(Path input,boolean peaks,int width) throws IOException {
        var ids=new HashSet<String>();
        long length=0;
        try (var reader=Files.newBufferedReader(input)) {
            String line;
            while ((line=reader.readLine())!=null) {
                if (line.isBlank()) continue;
                if (line.startsWith(">")) {
                    if (!ids.isEmpty()) checkLength(length,peaks,width);
                    String id=line.substring(1).strip().split("\\s+",2)[0];
                    if (id.isEmpty() || !ids.add(id)) throw new IOException("Empty or duplicate FASTA identifier");
                    length=0;
                } else {
                    if (ids.isEmpty() || !line.matches("[ACGTNacgtn]+"))
                        throw new IOException("Expected plain DNA FASTA with A/C/G/T/N sequence lines");
                    length+=line.length();
                }
            }
        }
        if (ids.isEmpty()) throw new IOException("No FASTA records");
        checkLength(length,peaks,width);
        return ids.size();
    }

    private static void checkLength(long n,boolean peaks,int width) throws IOException {
        if (peaks && n!=width || n<width) throw new IOException(peaks ?
                "Both P013 FASTAs must contain "+width+" bp windows" : "Sequence shorter than --maxw");
    }

    private Path stage(String key,String name) throws IOException {
        return Files.copy(file(key),dir.resolve(name));
    }

    private static Path report(Path source,String name) throws IOException {
        Path p=source.resolve(name);
        if (!Files.isRegularFile(p,LinkOption.NOFOLLOW_LINKS) || Files.size(p)==0)
            throw new IOException("Incomplete report "+name+". Inspect upstream.log");
        return p;
    }

    static long pipeline(Path source) throws IOException {
        var needed=new HashSet<>(List.of("center_seqs","center_control","psp","meme","dreme","centrimo","summary"));
        var pattern=java.util.regex.Pattern.compile("name:\\s+(\\S+)\\s+status:\\s+0\\s+time:.*");
        String last="";
        for (String line:Files.readAllLines(report(source,"progress_log.txt"))) {
            last=line.strip();
            if (!last.startsWith("name:")) continue;
            var row=pattern.matcher(last);
            if (!row.matches()) throw new IOException("Failed MEME-ChIP step. "+last);
            needed.remove(row.group(1));
        }
        if (!last.equals("Done") || !needed.isEmpty())
            throw new IOException("Incomplete MEME-ChIP progress log. Check "+needed+" and upstream.log");
        for (String file:List.of("meme-chip.html","meme_out/meme.xml","meme_out/meme.txt",
                "centrimo_out/centrimo.txt","centrimo_out/centrimo.html","seqs-centered","control-centered"))
            report(source,file);
        try (var table=Files.newBufferedReader(report(source,"summary.tsv"))) {
            String header=table.readLine();
            if (header==null || !header.startsWith("MOTIF_INDEX\tMOTIF_SOURCE\tMOTIF_ID\t"))
                throw new IOException("Unexpected MEME-ChIP summary");
            long rows=0;
            String line;
            while ((line=table.readLine())!=null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                var fields=line.split("\t",-1);
                if (fields.length<9 || !fields[0].equals(Long.toString(++rows)))
                    throw new IOException("Malformed MEME-ChIP summary row");
            }
            return rows;
        }
    }

    boolean execute(String action) throws IOException,InterruptedException {
        boolean modern=action.equals("streme"),chip=action.equals("chip");
        int min=0,max=chip ? 200 : 100;
        if (modern) {
            required("minw");
            required("maxw");
            min=FollowupSupport.integer(options,"minw",0,3,30);
            max=FollowupSupport.integer(options,"maxw",0,min,30);
        }
        Path bin=runtime(modern);
        long pos=checkFasta(stage("primary","primary.fa"),!modern,max);
        long neg=checkFasta(stage("control","control.fa"),!modern,max);
        if (chip && pos!=neg) throw new IOException("P013 needs one matching control per peak");
        if (hashes.get("primary").equals(hashes.get("control")))
            throw new IOException("Primary and control FASTAs are identical");
        manifest.put("primary_records",pos);
        manifest.put("control_records",neg);
        var cmd=new ArrayList<String>();
        cmd.add(bin.resolve(chip ? "meme-chip" : action).toString());
        String folder="out/reports";
        if (chip) {
            stage("background","background.bfile");
            stage("database","db.meme");
            cmd.addAll(List.of("-oc",folder,"-neg","control.fa","-bfile","background.bfile","-db","db.meme",
                    "-nmeme","600","-meme-mod","zoops","-meme-minw","6","-meme-maxw","18",
                    "-meme-maxsize","50000000","-dreme-e","0.00001","-dreme-m","20","primary.fa"));
        } else if (modern) {
            cmd.addAll(List.of("--p","primary.fa","--n","control.fa","--dna","--minw",String.valueOf(min),
                    "--maxw",String.valueOf(max),"--oc",folder));
        } else {
            cmd.addAll(List.of("-v","1","-oc",folder,"-png","-dna","-p","primary.fa","-n","control.fa",
                    "-e","0.00001","-m","20"));
        }
        warnings.add(modern ? "P235 specifies STREME 5.5.4. The supplied widths and group inputs are user choices. "
                +"Check holdout availability in motifs.tsv before interpreting significance."
                : "P013 did not specify a release. MEME Suite 4.12.0 uses the central 100 bp for DREME. "
                +"Verify the same assembly, pair order, stage inputs and parameters.");
        warnings.add("Review upstream.log for warnings and optional image conversion errors. "
                +"Keep reports private. They may include input sequences.");
        commands.add(cmd);
        CropSvCli.execute(cmd,dir,root.resolve("upstream.log"),timeout,false);
        Path reports=output.resolve("reports");
        long count=chip ? pipeline(reports) : 0;
        Path results=chip ? reports.resolve("dreme_out") : reports;
        String tool=modern ? "streme" : "dreme";
        report(results,tool+".html");
        report(results,tool+".txt");
        long n=ChipMotifXml.summarize(report(results,tool+".xml"),tool,output.resolve("motifs.tsv"));
        manifest.put(tool+"_motifs",n);
        if (chip) {
            long left=checkFasta(reports.resolve("seqs-centered"),true,100);
            long right=checkFasta(reports.resolve("control-centered"),true,100);
            manifest.put("centered_primary_records",left);
            manifest.put("centered_control_records",right);
            if (left!=pos || right!=neg)
                warnings.add("The suite retained "+left+" primary and "+right+" control records after centering. "
                        +"Review masked intervals before interpreting results.");
            manifest.put("chip_summary_rows",count);
            if (n==0) warnings.add("DREME returned no motifs. Check the other MEME-ChIP stages separately.");
            return count>0;
        }
        return n>0;
    }
}
