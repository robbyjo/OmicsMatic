/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;

final class AdmixTools2Inputs {
    private AdmixTools2Inputs() {}
    static final List<String> FILES=List.of("f2-rds","graph","graph2","left","right","populations","admix-constraints","init-graph");
    private static final List<String> GENOTYPES=List.of(".geno",".snp",".ind",".bed",".bim",".fam");

    static Map<String,String> resolve(Map<String,String> opts) throws IOException {
        var result=new LinkedHashMap<>(opts);
        for(String key:List.of("out","rscript","timeout-seconds","r-library"))result.remove(key);
        var paths=new ArrayList<>(FILES);paths.add("geno-prefix");paths.add("f2-dir");
        for(String key:paths) if(result.containsKey(key)){
            Path path=Path.of(result.get(key)).toAbsolutePath().normalize();
            if(FILES.contains(key) && !Files.isRegularFile(path))throw new NoSuchFileException("Missing --"+key+" "+path);
            if(key.equals("f2-dir") && !Files.isDirectory(path))throw new NoSuchFileException("Missing precomputed f2 directory "+path);
            if(key.equals("geno-prefix")) {
                boolean eigen=List.of(".geno",".snp",".ind").stream().allMatch(s->Files.isRegularFile(Path.of(path+s)));
                boolean plink=List.of(".bed",".bim",".fam").stream().allMatch(s->Files.isRegularFile(Path.of(path+s)));
                if(!eigen && !plink) throw new NoSuchFileException("Missing complete .geno/.snp/.ind or .bed/.bim/.fam input set for prefix "+path);
            }
            result.put(key,path.toString());
        }
        return result;
    }

    static Map<String,Object> hashes(Map<String,String> o,Path stage) throws Exception {
        var sums=new TreeMap<String,Object>();
        for(String key:FILES) if(o.containsKey(key))sums.put(key,FollowupSupport.hash(Path.of(o.get(key))));
        if(o.containsKey("geno-prefix")) for(String ext:GENOTYPES){
            Path p=Path.of(o.get("geno-prefix")+ext);if(Files.isRegularFile(p))sums.put("geno-prefix"+ext,FollowupSupport.hash(p));
        }
        if(o.containsKey("f2-dir")){
            Path root=Path.of(o.get("f2-dir"));var md=MessageDigest.getInstance("SHA-256");int count=0;
            try(var paths=Files.walk(root,FileVisitOption.FOLLOW_LINKS)){
                for(Path p:paths.filter(f->!f.startsWith(stage.toAbsolutePath()) && Files.isRegularFile(f)).sorted().toList()){
                    String name=root.relativize(p).toString().replace('\\','/');
                    md.update(name.getBytes(StandardCharsets.UTF_8));md.update((byte)0);
                    md.update(FollowupSupport.hash(p).getBytes(StandardCharsets.US_ASCII));md.update((byte)0);count++;
                }
            }
            if(count==0)throw new NoSuchFileException("No input files under --f2-dir "+root);
            sums.put("f2-dir",Map.of("regular_files",count,"relative_name_and_full_byte_hash_sha256",HexFormat.of().formatHex(md.digest())));
        }
        return sums;
    }
}
