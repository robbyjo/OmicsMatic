/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import static org.jlinalg.cli.NextflowFiles.*;

/** Connects each source-defined Hi-C process to a prepared Conda prefix and its installed package records. */
final class NfcoreHic210Conda {
    private record Package(String name,String version,String build,String url,String sha256,String md5,String metadataHash) {
        boolean matchesArchive(Map<?,?> actual) {
            boolean hasSha=actual.get("sha256") instanceof String h && !h.isEmpty();
            boolean hasMd5=actual.get("md5") instanceof String m && !m.isEmpty();
            return (hasSha && sha256!=null || hasMd5 && md5!=null)
                    && !(hasSha && sha256!=null && !sha256.equals(actual.get("sha256")))
                    && !(hasMd5 && md5!=null && !md5.equals(actual.get("md5")));
        }
    }
    private record Environment(String prefix, Map<String,Package> metadata) {}
    private final String home;
    private final Map<String,Environment> aliases;
    private final List<Environment> environments;
    private final String condaHash, activateHash;

    private NfcoreHic210Conda(String home, Map<String,Environment> aliases, List<Environment> environments,
            String condaHash, String activateHash) {
        this.home=home;
        this.aliases=Map.copyOf(aliases);
        this.environments=List.copyOf(environments);
        this.condaHash=condaHash;
        this.activateHash=activateHash;
    }

    static NfcoreHic210Conda read(Path file,NfcoreHic210Request.Request request) throws IOException {
        return parse(object(json(file,67108864)),request);
    }

    private static String safePath(Object value) throws IOException {
        String path=NfcoreHic210Request.path(value);
        for (String component:path.substring(1).split("/")) {
            NfcoreHic210Request.token(component,"Conda path component");
            if (component.contains(":")) throw new IOException("Choose a Conda path without PATH separators.");
        }
        return path;
    }

    private static String digest(Object value) throws IOException {
        String result=text(value);
        if (!result.matches("[a-f0-9]{64}")) throw new IOException("Invalid SHA-256 in the Conda environment declaration");
        return result;
    }

    static NfcoreHic210Conda parse(Map<?,?> supplied,NfcoreHic210Request.Request request) throws IOException {
        var profile=NfcoreHic210Profile.objectResource("RECIPES.json",NfcoreHic210Profile.RECIPES);
        if (!request.conda() || !request.condaHome().equals(safePath(supplied.get("conda_home"))))
            throw new IOException("Conda activation home differs from the request");
        integer(supplied.get("schema_version"),1,1);
        for (String field:List.of("pipeline","revision","channels","processes")) {
            if (!profile.get(field).equals(supplied.get(field))) throw new IOException("Original Hi-C Conda profile differs: "+field);
        }
        var originals=new HashMap<String,List<String>>();
        for (Object item:list(profile.get("environments"))) {
            var row=object(item);
            originals.put(text(row.get("id")),strings(row.get("recipe")));
        }
        var installed=new TreeMap<String,Environment>();
        var prefixes=new HashSet<String>();
        for (Object item:list(supplied.get("environments"))) {
            var row=object(item);
            String id=text(row.get("id")),prefix=safePath(row.get("prefix"));
            List<String> direct=originals.get(id);
            if (direct==null || !direct.equals(strings(row.get("recipe"))) || installed.containsKey(id) || !prefixes.add(prefix))
                throw new IOException("Unknown, duplicate or changed Conda environment: "+id);
            var packages=new HashMap<String,Map<?,?>>();
            var metadata=new TreeMap<String,Package>();
            for (Object pkg:list(row.get("packages"))) {
                var record=object(pkg);
                String name=text(record.get("name")),version=text(record.get("version")),build=text(record.get("build"));
                String file=name+"-"+version+"-"+build+".json";
                if (!file.matches("[A-Za-z0-9_.+!-]+") || packages.putIfAbsent(name,record)!=null)
                    throw new IOException("Invalid or duplicate Conda package in "+id+": "+name);
                String url=text(record.get("url"));
                if (!(url.startsWith("https://conda.anaconda.org/bioconda/") || url.startsWith("https://conda.anaconda.org/conda-forge/"))
                        || !(url.endsWith(".conda") || url.endsWith(".tar.bz2")))
                    throw new IOException("Missing source archive for Conda package "+name);
                boolean sha=record.get("sha256") instanceof String v && v.matches("[0-9a-f]{64}");
                boolean md5=record.get("md5") instanceof String v && v.matches("[0-9a-f]{32}");
                if (!sha && !md5) throw new IOException("Missing archive checksum for Conda package "+name);
                metadata.put(file,new Package(name,version,build,url,sha?text(record.get("sha256")):null,md5?text(record.get("md5")):null,
                        digest(record.get("metadata_sha256"))));
            }
            for (String spec:direct) {
                String[] parts=spec.split("::|=",3);
                var pkg=packages.get(parts[1]);
                if (pkg==null) throw new IOException("Missing source dependency "+spec+" in "+id);
                String resolved=text(pkg.get("version")),url=text(pkg.get("url"));
                if (!(resolved.equals(parts[2]) || resolved.startsWith(parts[2]+"."))
                        || !url.startsWith("https://conda.anaconda.org/"+parts[0]+"/"))
                    throw new IOException("Resolved Conda dependency differs from "+spec+" in "+id);
            }
            installed.put(id,new Environment(prefix,Map.copyOf(metadata)));
        }
        if (!installed.keySet().equals(originals.keySet()))
            throw new NextflowProcess.Unavailable("Some required nf-core/hic Conda environments are absent. Complete the versioned setup before running.");
        var aliases=new TreeMap<String,Environment>();
        for (Object item:list(profile.get("processes"))) {
            var row=object(item);
            aliases.put(text(row.get("alias")),installed.get(text(row.get("recipe_id"))));
        }
        var activation=object(supplied.get("activation"));
        return new NfcoreHic210Conda(request.condaHome(),aliases,List.copyOf(installed.values()),
                digest(activation.get("conda_sha256")),digest(activation.get("activate_sha256")));
    }

    String coolerPrefix() {
        return aliases.get("COOLER_DUMP").prefix();
    }

    String overlay(int cpus,long memory) {
        var config=new StringBuilder("env.MPLCONFIGDIR = '.matplotlib'\n");
        config.append("env.PYTHONNOUSERSITE = '1'\nenv.PYTHONDONTWRITEBYTECODE = '1'\n")
                .append("process.executor = 'local'\nexecutor.cpus = ").append(cpus)
                .append("\nexecutor.memory = '").append(memory).append(" B'\nprocess {\n");
        for (var entry:new TreeMap<>(aliases).entrySet())
            config.append("  withName: '").append(entry.getKey()).append("' { conda = '")
                    .append(entry.getValue().prefix()).append("' }\n");
        return config.append("}\n").toString();
    }

    void health(Path admission,NextflowProcess.Limits limits) throws IOException {
        Path work=directory(admission);
        var baseEnv=Map.of("PATH",home+"/bin:/usr/bin:/bin","LC_ALL","C.UTF-8",
                "PYTHONNOUSERSITE","1","PYTHONDONTWRITEBYTECODE","1");
        var process=NfcoreProcess.executeSession(List.of(home+"/bin/conda","info","--json"),baseEnv,
                work.resolve("conda-info"),work,work,limits,()->{},()->{});
        if (!home.equals(text(object(json(process.stdout(),1048576)).get("conda_prefix"))))
            throw new IOException("Conda reports an activation prefix different from the requested conda_home.");
        var programs=Map.of("COOLER_DUMP","cooler","MULTIQC","multiqc","HIC_FIND_TADS","hicFindTADs");
        for (var task:new TreeMap<>(programs).entrySet()) {
            String program=task.getValue(),prefix=aliases.get(task.getKey()).prefix();
            Path executable=Path.of(prefix,"bin",program);
            if (!Files.isExecutable(executable)) throw new NextflowProcess.Unavailable("Missing "+executable+". Restore the documented Conda lock.");
            var env=Map.of("PATH",prefix+"/bin:/usr/bin:/bin","LC_ALL","C.UTF-8",
                    "PYTHONNOUSERSITE","1","PYTHONDONTWRITEBYTECODE","1");
            Path record=work.resolve(program+"-version");
            try {
                NfcoreProcess.executeSession(List.of(executable.toString(),"--version"),env,record,
                        work,work,limits,()->{},()->{});
            } catch (IOException e) {
                if (Files.isRegularFile(record.resolve("process.json"))) {
                    var ledger=object(json(record.resolve("process.json"),67108864));
                    if (ledger.containsKey("exit_code") && integer(ledger.get("exit_code"),0,255)!=0
                            && list(ledger.get("owned_live_after_cleanup")).isEmpty())
                        throw new NextflowProcess.Unavailable(program+" cannot start in its installed environment. Inspect "
                                +record.resolve("process.stderr")+" and restore the tested package lock before retrying.");
                }
                throw e;
            }
        }
    }

    void verifyInstalled(Path session) throws IOException {
        Path base=Path.of(home);
        verifyFile(base.resolve("bin/conda"),condaHash,true);
        verifyFile(base.resolve("bin/activate"),activateHash,false);
        for (var environment:environments) {
            Path prefix=Path.of(environment.prefix());
            if (prefix.startsWith(session) || session.startsWith(prefix) || prefix.equals(base))
                throw new IOException("Conda process prefixes must be separate from the base runtime and the workflow directory");
            Path meta=prefix.resolve("conda-meta");
            if (!Files.isDirectory(meta)) throw new NextflowProcess.Unavailable("Missing installed Conda prefix "+prefix+". Restore the declared environment before running.");
            directory(meta);
            var actual=new HashSet<String>();
            try (var files=Files.newDirectoryStream(meta,"*.json")) {
                for (Path file:files) {
                    String name=file.getFileName().toString();
                    Package expected=environment.metadata().get(name);
                    if (expected==null) throw new IOException("Unexpected installed Conda package: "+file);
                    byte[] raw=bytes(file,67108864);
                    if (!sha(raw).equals(expected.metadataHash())) throw new IOException("Changed installed Conda package record: "+file);
                    var pkg=object(SimpleJson.parse(utf8(raw)));
                    if (!expected.name().equals(pkg.get("name")) || !expected.version().equals(pkg.get("version"))
                            || !expected.build().equals(pkg.get("build")) || !expected.url().equals(pkg.get("url"))
                            || !expected.matchesArchive(pkg))
                        throw new IOException("Installed Conda archive identity differs: "+file);
                    actual.add(name);
                }
            }
            if (!actual.equals(environment.metadata().keySet())) throw new IOException("Installed Conda package census differs at "+prefix);
        }
    }

    private static void verifyFile(Path file,String expected,boolean executable) throws IOException {
        if (!Files.isRegularFile(file) || (executable && !Files.isExecutable(file)))
            throw new NextflowProcess.Unavailable("Conda prerequisite is missing or inaccessible at "+file+". Restore the prepared runtime and retry.");
        if (!pin(file.toRealPath(),268435456L,()->{}).sha256().equals(expected))
            throw new IOException("Changed Conda prerequisite: "+file);
    }
}
