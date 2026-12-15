/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonArray;
import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;
import java.net.URI;
import java.net.http.HttpClient;
import java.net.http.HttpRequest;
import java.net.http.HttpResponse;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.time.Duration;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Authenticated Michigan service operations and entirely local request/result replay. */
final class MichiganImputationOriginal {
    private MichiganImputationOriginal() { }
    static final URI ORIGIN = URI.create("https://imputationserver.sph.umich.edu");
    static final URI SUBMIT = ORIGIN.resolve("/api/v2/jobs/submit/imputationserver2");
    static final URI CATALOG = ORIGIN.resolve("/api/v2/server/apps/imputationserver2");
    static final Set<String> OPTIONS = Set.of("out","file","job-id","metadata","result-file","token-env",
            "sha256","expected-application");
    static final Set<String> SUBMIT_OPTIONS = Set.of("out","vcf","files","panel","build","population",
            "mode","phasing","r2-filter","aes-encryption","meta","job-name","send","token-env");
    // Whole-genome panels identified in the Michigan API reference. Local inputs use the array build.
    private static final Set<String> PANELS = Set.of("hrc-r1.1","1000g-phase-3-v5","1000g-phase-1",
            "gasp-v2","genome-asia-panel","hapmap-2");
    private static final Set<String> POPULATIONS = Set.of("eur","afr","asn","amr","sas","eas","AA",
            "mixed","all","off");

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        String expected=opts.get("expected-application");
        if (expected!=null && (expected.isBlank() || expected.chars().anyMatch(Character::isISOControl)))
            throw new IOException("Supply the exact application label from the archived job response");
        TopmedOriginal.run(opts,out,manifest,warnings,ORIGIN,"Michigan");
        if (!manifest.containsKey("upstream_application"))
            warnings.add("The supplied job details omit the application label. The workflow release cannot be established from these metadata.");
    }

    static int submit(boolean requested, Map<String,String> opts, PrintStream out, PrintStream err) throws IOException {
        boolean send=FollowupSupport.bool(opts,"send",false);
        if (!requested && send) throw new IOException("prepare is offline. For an authorized live request select submit-original and --send true");
        return TopmedSubmission.run(requested && send,opts,out,err,SUBMIT,"Michigan","MIS_TOKEN",
                MichiganImputationOriginal::fields,MichiganImputationOriginal::verifyServiceCatalog);
    }

    static Map<String,String> fields(Map<String,String> opts) throws IOException {
        String panel=FollowupSupport.required(opts,"panel");
        if (!PANELS.contains(panel)) throw new VariantScoreAnalysis.Unavailable(
                "Select a documented Michigan whole-genome panel, such as hrc-r1.1 or 1000g-phase-3-v5. For historical TOPMed analyses restore their original outputs");
        String phasing=choice(opts.getOrDefault("phasing","eagle"),"phasing",Set.of("eagle","beagle","no_phasing"));
        if (phasing.equals("beagle") && !panel.startsWith("1000g-") && !panel.equals("hrc-r1.1"))
            throw new IOException("Michigan documents Beagle 5.4 for HRC and 1000 Genomes. Select a supported panel or phasing option");
        var form=new LinkedHashMap<String,String>();
        form.put("refpanel",panel);
        form.put("build",choice(FollowupSupport.required(opts,"build"),"build",Set.of("hg19","hg38")));
        form.put("population",choice(FollowupSupport.required(opts,"population"),"population",POPULATIONS));
        form.put("mode",choice(opts.getOrDefault("mode","imputation"),"mode",Set.of("imputation","qc_only")));
        form.put("phasing",phasing);
        form.put("r2Filter",choice(opts.getOrDefault("r2-filter","0"),"r2-filter",Set.of("0","0.001","0.1","0.2","0.3")));
        TopmedSubmission.addJobSettings(form,opts);
        return form;
    }

    private static String choice(String value,String name,Set<String> allowed) throws IOException {
        if (!allowed.contains(value)) throw new IOException("Choose --"+name+" from "+String.join(", ",allowed.stream().sorted().toList()));
        return value;
    }

    private static void verifyServiceCatalog(String token,Map<String,String> fields,Map<String,Object> receipt) throws Exception {
        var request=HttpRequest.newBuilder(CATALOG).GET().timeout(Duration.ofSeconds(30)).header("Accept","application/json")
                .header("X-Auth-Token",token).build();
        HttpResponse<InputStream> response;
        try {
            response=HttpClient.newBuilder().followRedirects(HttpClient.Redirect.NEVER).connectTimeout(Duration.ofSeconds(15)).build()
                    .send(request,HttpResponse.BodyHandlers.ofInputStream());
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Cannot read the Michigan application catalog. Check service availability before submitting");
        }
        try (InputStream in=response.body()) {
            if (response.statusCode()!=200) throw new VariantScoreAnalysis.Unavailable(
                    "Michigan catalog returned HTTP "+response.statusCode()+". Check your Michigan token and service availability before submitting");
            byte[] bytes=in.readNBytes(4*1024*1024+1);
            if (bytes.length>4*1024*1024) throw new IOException("Unduly large Michigan application catalog. Review the service response");
            receipt.put("service_panel_key",selectPanel(new String(bytes,StandardCharsets.UTF_8),fields.get("refpanel"),fields.get("population")));
        }
    }

    static String selectPanel(String response,String panel,String population) throws IOException {
        try {
            JsonArray params=JsonParser.parseString(response).getAsJsonObject().getAsJsonArray("params");
            JsonArray panels=parameterValues(params,"refpanel"), populations=parameterValues(params,"population");
            List<String> matches=new ArrayList<>();
            for (JsonElement p:panels) {
                String key=p.getAsJsonObject().get("key").getAsString();
                String[] parts=key.split("@",-1);
                if (parts.length==3 && parts[1].equals(panel) && !parts[2].isBlank()) matches.add(key);
            }
            if (matches.size()!=1) throw new VariantScoreAnalysis.Unavailable(
                    "The selected Michigan panel is absent or has ambiguous active versions. Verify its current ID in the service");
            String key=matches.get(0);
            for (JsonElement p:populations) {
                JsonObject group=p.getAsJsonObject();
                String groupKey=group.get("key").getAsString();
                if (!groupKey.equals(key) && !groupKey.equals(panel)) continue;
                for (JsonElement v:group.getAsJsonArray("values"))
                    if (population.equals(v.getAsJsonObject().get("key").getAsString())) return key;
            }
            throw new VariantScoreAnalysis.Unavailable("Michigan does not list this population for the selected panel. Check the active panel and population in the service");
        } catch (RuntimeException ex) {
            throw new IOException("Unrecognized Michigan application catalog. Check the current service schema before submitting");
        }
    }
    private static JsonArray parameterValues(JsonArray parameters,String id) throws IOException {
        for (JsonElement p:parameters) {
            JsonObject param=p.getAsJsonObject();
            if (id.equals(param.get("id").getAsString())) return param.getAsJsonArray("values");
        }
        throw new IOException("Michigan catalog lacks a "+id+" selector. Check the current application");
    }
}
