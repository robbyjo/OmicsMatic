/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.File;
import java.io.IOException;
import java.math.BigInteger;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;

final class CaviarOriginal {
    static final Set<String> OPTIONS=Set.of("z","ld","ld-variants","alignment","profile","model-version","max-causal","gamma","rho","executable","timeout-seconds","out");
    private static final Map<String,String> HASHES=Map.of("2.0","74b47af142793d49a7131e1d81d2080e60934ab20701ef00326fe5961a89c56b",
            "2.2","5934f904280421ec2b0e63f000b8e2594acb94b917a601c0c0b6c43e25e4374d");
    private CaviarOriginal() {}

    static void fit(Map<String,String> opts,Path work,Path attempt,Map<String,Object> manifest,List<String> warnings) throws Exception {
        boolean p104="p104".equals(opts.getOrDefault("profile","standard"));
        String version=opts.getOrDefault("model-version",p104?"2.0":"2.2");
        if (!HASHES.containsKey(version)) throw new IOException("--model-version must be 2.0 or 2.2.");
        double gamma=FollowupSupport.number(opts,"gamma",.01),rho=FollowupSupport.number(opts,"rho",.95);
        if (!(gamma>0 && gamma<1)) throw new IOException("--gamma must be strictly between zero and one.");
        if (!(rho>=0 && rho<1)) throw new IOException("--rho must be in [0,1) for the original cumulative probability loop.");
        int timeout=FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        var inputHashes=new LinkedHashMap<String,String>();
        for (String key:List.of("z","ld","ld-variants")) if (opts.containsKey(key))
            inputHashes.put(key,FollowupSupport.hash(CaviarInputs.requireFile(opts,key)));
        manifest.put("input_sha256",inputHashes);
        var locus=CaviarInputs.read(opts,work,warnings);
        int count=locus.axis().size();
        int cap=FollowupSupport.integer(opts,"max-causal",p104?1:Math.min(2,count),1,count);
        if (p104 && cap!=1) throw new IOException("P104 used at most one causal variant. Select --profile standard for a multi-causal analysis.");
        checkCounter(count,cap);
        Path executable=runtime(opts,version);
        String digest=FollowupSupport.hash(executable);
        manifest.put("executable_sha256",digest);
        manifest.put("model_version",version);
        manifest.put("profile",opts.getOrDefault("profile","standard"));
        Path probe=Files.createDirectory(work.resolve("version"));
        FollowupSupport.process(List.of(executable.toString(),"-v"),probe,Math.min(timeout,30));
        String header=Files.readString(probe.resolve("external.log"));
        if (!header.lines().anyMatch(line->line.trim().equals("version "+version+":")))
            throw new NoSuchFileException("Selected executable does not advertise requested CAVIAR "+version+".");
        Path original=Files.createDirectory(attempt.resolve("original"));
        FollowupSupport.process(List.of(executable.toString(),"-l",locus.ld().toAbsolutePath().toString(),
                "-z",locus.z().toAbsolutePath().toString(),"-o","caviar","-c",Integer.toString(cap),
                "-g",Double.toString(gamma),"-r",Double.toString(rho),"-f","1"),original,timeout);
        Pattern banner=Pattern.compile("\\|\\s*CAVIAR!\\s*\\|\\s*v"+Pattern.quote(version)+"\\s*\\|");
        boolean confirmed=false;
        var reported=new HashSet<String>();
        try (var in=Files.newBufferedReader(original.resolve("external.log"))) {
            for (String line;(line=in.readLine())!=null;) {
                if (banner.matcher(line).find()) confirmed=true;
                String lower=line.toLowerCase(java.util.Locale.ROOT);
                if ((lower.contains("warning:") || lower.contains("singular")) && reported.add(line.strip()))
                    warnings.add("Original CAVIAR: "+line.strip());
            }
        }
        if (!confirmed) throw new NoSuchFileException("Actual analysis banner does not match CAVIAR "+version+". An older 2.1 executable reports 2.0 for -v. Install the requested release.");
        if (!digest.equals(HASHES.get(version))) warnings.add("The original executable reports CAVIAR "+version+" and has a different build fingerprint from the validated Linux binary. Its SHA-256 is recorded in manifest.yaml.");
        manifest.put("max_causal",cap);manifest.put("rho",rho);manifest.put("gamma",gamma);
        manifest.put("ld_spectrum",EcaviarInputs.spectrum(locus.ld(),count,"CAVIAR",warnings));
        CaviarOriginalResults.summarize(attempt,locus.axis().stream().map(FinemapTables.Variant::rsid).toList(),cap,rho,gamma,warnings);
    }

    // The original nCr multiplies the entire falling factorial before division in a signed long.
    static void checkCounter(int variants,int cap) throws IOException {
        BigInteger product=BigInteger.ONE;
        BigInteger factorial=BigInteger.ONE;
        BigInteger total=BigInteger.ONE;
        BigInteger limit=BigInteger.valueOf(Long.MAX_VALUE);
        for (int i=1;i<=cap;i++) {
            product=product.multiply(BigInteger.valueOf(variants+1L-i));
            factorial=factorial.multiply(BigInteger.valueOf(i));
            total=total.add(product.divide(factorial));
            if (product.compareTo(limit)>0 || total.compareTo(limit)>0)
                throw new IOException("Original signed-long configuration counter would overflow. Reduce --max-causal or the number of variants.");
        }
    }

    private static Path runtime(Map<String,String> opts,String version) throws IOException {
        String selected=opts.getOrDefault("executable",System.getenv("CAVIAR_EXECUTABLE"));
        if (selected!=null) {
            Path exe=Path.of(selected);
            if (Files.isRegularFile(exe) && Files.isExecutable(exe)) return exe.toAbsolutePath().normalize();
            if (exe.getParent()!=null) throw new NoSuchFileException("Cannot execute selected CAVIAR "+selected+".");
        } else {
            Path local=Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","caviar",version,"bin","CAVIAR");
            if (Files.isRegularFile(local) && Files.isExecutable(local)) return local.toAbsolutePath();
            selected="CAVIAR";
        }
        for (String p:System.getenv().getOrDefault("PATH","").split(Pattern.quote(File.pathSeparator))) {
            if (p.isBlank()) continue;
            Path exe=Path.of(p,selected);
            if (Files.isRegularFile(exe) && Files.isExecutable(exe)) return exe.toAbsolutePath();
        }
        throw new NoSuchFileException("Cannot find CAVIAR "+version+". Build the original source and supply --executable.");
    }
}
