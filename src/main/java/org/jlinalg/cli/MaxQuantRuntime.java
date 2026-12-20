/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.Unavailable;

/** Explicit opt-in only. The user supplies their private licensed distribution and runtime. */
final class MaxQuantRuntime {
    private MaxQuantRuntime() {}

    static List<String> probe(Map<String,String> options,MaxQuantDesign design,Path dir,Map<String,Object> m)
            throws Exception {
        String hint="Supply --program with your licensed MaxQuantCmd.dll or MaxQuantCmd.exe for "
                +design.version()+". For portable DLLs set --runner to dotnet";
        if (!options.containsKey("program")) throw new Unavailable(hint);
        Pin program=input(options,"program");
        String name=program.path().getFileName().toString();
        boolean dotnet=name.equalsIgnoreCase("MaxQuantCmd.dll");
        if (!dotnet && !name.equalsIgnoreCase("MaxQuantCmd.exe")) throw new IOException(hint);
        var command=new ArrayList<String>();
        if (dotnet || options.containsKey("runner"))
            command.add(FollowupSupport.executable(options.getOrDefault("runner","dotnet")));
        command.add(program.path().toString());
        checkVersion(command,dir,design.version());
        program.check();
        m.put("program_sha256",program.sha256());
        return List.copyOf(command);
    }

    static void checkVersion(List<String> command,Path dir,String version) throws Exception {
        var probe=new ArrayList<>(command);
        probe.add("--version");
        Path file=dir.resolve("version.log");
        if (process(probe,file,dir,60)!=0 || Files.size(file)>1024*1024 ||
                !Pattern.compile("(?<![\\d.])"+Pattern.quote(version)+"(?![\\d.])").matcher(Files.readString(file)).find())
            throw new Unavailable("Cannot verify MaxQuantCmd version "+version+". Check your installation and runner");
    }

    static void execute(List<String> prefix, boolean dry, int timeout, MaxQuantDesign design,Path dir,
                        Path scratch,Map<String,Object> m, List<String> warnings) throws Exception {
        var command=new ArrayList<>(prefix);
        command.add(scratch.resolve("mqpar.xml").toAbsolutePath().toString());
        if (dry) command.add("--dryrun");
        var log=dir.resolve(dry?"jobs.log":"maxquant.log");
        int status=process(command,log,scratch,timeout);
        if (status!=0) throw new IOException("MaxQuantCmd exited "+status+
                ". Check input format, free space, read access and the selected runtime. "+diagnostic(log));
        if (dry) {
            if (Files.size(log)==0 || Files.size(log)>8*1024*1024 ||
                    !Pattern.compile("(?m)^\\h*\\d+(?:\\h*[:.)-]\\h*|\\h+)\\p{L}").matcher(Files.readString(log)).find())
                throw new IOException("No numbered jobs from --dryrun. Verify the selected MaxQuant version and job format");
            warnings.add("DRY_RUN. Review jobs.log. A job list does not validate identification or quantitation.");
            m.put("vendor_step","dry-run");
            return;
        }
        List<Path> outputs=new ArrayList<>();
        for (Path base:List.of(scratch.resolve("raw"),scratch)) {
            var folder=base.resolve("combined/txt");
            if (Files.isDirectory(folder,LinkOption.NOFOLLOW_LINKS)) outputs.add(folder);
        }
        if (outputs.size()!=1)
            throw new IOException("Expected one new combined/txt directory. Check the vendor output layout");
        Path txt=outputs.get(0);
        if (!txt.toRealPath().startsWith(scratch.toRealPath())) throw new IOException("Output escaped the job directory");
        for (String name:List.of("summary.txt","parameters.txt","proteinGroups.txt","evidence.txt")) {
            Path f=txt.resolve(name);
            if (!Files.isRegularFile(f,LinkOption.NOFOLLOW_LINKS) || Files.size(f)==0)
                throw new IOException("MaxQuant output "+name+" missing or empty. Check the job and export settings");
            if (name.equals("proteinGroups.txt") || name.equals("evidence.txt")) {
                try (var in=Files.newBufferedReader(f)) {
                    var fields=Arrays.asList(in.readLine().replace("\ufeff","").split("\t",-1));
                    if (!fields.contains(name.equals("proteinGroups.txt")?"Protein IDs":"Raw file")
                            || in.readLine()==null)
                        throw new IOException("Check the header and result rows of "+name);
                }
            }
            m.put(name.replace('.','_')+"_sha256",FollowupSupport.hash(f));
        }
        MaxQuantExports.compare(design,txt.resolve("parameters.txt"),txt.resolve("summary.txt"),dir,m,warnings);
        Files.move(txt.getParent(),dir.resolve("combined"));
        m.put("vendor_step","run");
        warnings.add("Review the combined/txt files and matching run settings before downstream analysis. "+
                "Original logs and vendor XML refer to the temporary input copies.");
    }
}
