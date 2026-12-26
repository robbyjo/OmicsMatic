/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

/** One task or RHEO operation at a time through a separately installed Seven Bridges Python client. */
public final class SevenBridgesTaskCli {
    private SevenBridgesTaskCli() {}
    static final int MAX_REQUEST_BYTES = 2 * 1024 * 1024;
    private static final String DRIVER = "/org/jlinalg/sevenbridges/task.py";
    private static final String HELP = """
            sb-task draft|start|status --input request.json --python EXE --out NEW --live eu
              draft also requires --allow create-draft. Creates one remote DRAFT without execution.
              start also requires --allow start-task. Starts one DRAFT and can incur charges.
              status reads one task. No automatic retries or polling.
            sb-task review|rheo-review --input request.json --python EXE --out NEW --live eu
              One read only. Omit --allow. Review a non-batch DRAFT with project, app, task, name
              and exact inputs, or a full rheo-run request with supported types and defaults.
              Inspect review.tsv and the platform. Keep the reviewed JSON file unchanged.
              For start or rheo-run, add --reviewed-sha256 HEX from review.tsv to the same
              request and supply the separate --allow option. A new read must match before submission.
              The platform can still change after the final read. Check state before retrying.
            sb-task outputs --input expected.json (--task exported.json | --python EXE --live eu) --out NEW
              Supply project, app, task and ports. Each port needs type File or File[] (include array count).
              Set secondary for the exact companion count per file. Default zero. Omit --allow.
              Use full task details offline, or read one task via the SDK. Only COMPLETED regular tasks.
              Check outputs.tsv and WARNINGS.md. IDs only. Verify identity and file contents separately.
            sb-task rheo-report --input expected.json --runs exported.json --out NEW
              Offline Java. Use one rheo-status request and its detailed run export, or two arrays.
              Include nested automation and package objects. No network, Python or --allow.
              Inspect run-report.tsv in expected order. STOP, WAIT or MISSING means hold outputs.
              A completed audit does not establish workflow success. Check WARNINGS.md.
            sb-task rheo-validate --input request.json (--package exported.json | --schema schema.json) --out NEW
              Java only. Include inputs, even if empty. No account, network, Python or --allow.
              Check validation.tsv and WARNINGS.md. LOCAL_PARTIAL requires a manual type check.
              Neither result confirms a hosted deployment, permissions or cost.
            sb-task rheo-check|rheo-run|rheo-status|rheo-state --input request.json --python EXE --out NEW --live eu
              Require automation and package UUIDs and exact version in every RHEO request.
              rheo-check reads package metadata. Include inputs to check names, defaults, resources and typed lists.
              Check PARTIAL before starting a run. Review custom types and resource permissions.
              Verify permissions, settings and full types with your own deployment.
              rheo-run needs --allow start-automation plus name and inputs. This can incur charges.
              rheo-status and rheo-state need a run UUID. Only a digest of the state is written.
              See docs/literature/sevenbridges-rheo.md. Live workflows require your own RHEO access.
            For API calls supply sevenbridges-python 2.11.2 and a private SB_AUTH_TOKEN environment variable.
            Do not put credentials in the command or input. Use --no-log --no-config.
            draft JSON fields are project, app, name, inputs. Use deployed CWL port names.
            Unreviewed start and status JSON fields are project, app, task (canonical UUID).
            Use owner/project and owner/project/app/revision. Verify data permissions before use.
            For synthetic tests only replace --live eu with --test-port PORT --test-ca CERT.
            Local HTTPS tests never use the platform credential.
            Review WARNINGS.md, analysis-status.json and task.tsv or automation.tsv. Completed means the API call
            succeeded. Inspect the actual task status separately. SKIP3 means missing prerequisites.
            FAIL2. Check the platform before repeating an uncertain submission.
            """;

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String action = args[0];
            boolean report = action.equals("rheo-report");
            boolean outputs = action.equals("outputs");
            boolean localTask = outputs && Arrays.asList(args).contains("--task");
            boolean offline = report || action.equals("rheo-validate");
            if (!offline && !outputs && !Set.of("draft","start","review","status","rheo-review","rheo-check","rheo-run","rheo-status","rheo-state").contains(action))
                throw new IllegalArgumentException("Choose draft, review, start, status, outputs or a RHEO operation");
            var opts = options(Arrays.copyOfRange(args,1,args.length), localTask
                    ? Set.of("input","task","out")
                    : report
                    ? Set.of("input","runs","out")
                    : offline
                    ? Set.of("input","out","package","schema","python","allow","live","test-port","test-ca")
                    : Set.of("python","input","out","reviewed-sha256",
                    "allow","live","test-port","test-ca"));
            int[] exit = {0};
            var warnings = new ArrayList<String>();
            var job = offline || outputs ? Map.of("out", required(opts, "out")) : opts;
            transaction(job,"sb-task",(dir,manifest) -> {
                manifest.put("action",action);
                manifest.put("client", offline || localTask ? "local Java" : "sevenbridges-python 2.11.2");
                if (offline || outputs || opts.containsKey("reviewed-sha256") || action.endsWith("review"))
                    manifest.put("options", Map.of());
                try {
                    if (report) RheoReport.write(opts,dir,manifest,warnings);
                    else if (offline) SevenBridgesValidation.validate(opts,dir,manifest,warnings);
                    else {
                        var request = outputs ? SevenBridgesOutputs.request(opts, manifest) : null;
                        if (localTask) {
                            warnings.add("OFFLINE. Local export only. Verify its origin and freshness.");
                            Object task = SevenBridgesValidation.readJson(opts,"task",manifest);
                            SevenBridgesOutputs.write(request,task,dir,warnings);
                        } else execute(opts,action,dir,manifest,warnings,request);
                    }
                } catch (NoSuchFileException missing) {
                    exit[0] = 3;
                    warnings.add("SKIP3. ANALYSIS SKIPPED. " + missing.getFile());
                } catch (IllegalArgumentException error) {
                    exit[0] = 2;
                    warnings.add("FAIL2. ANALYSIS FAILED. " + error.getMessage());
                } catch (Exception error) {
                    exit[0] = 2;
                    warnings.add(offline || localTask ? "FAIL2. Local validation failed. Check file permissions and the JSON exports."
                            : "FAIL2. ANALYSIS FAILED. Check the Python installation, connection and output permissions.");
                }
                if (exit[0] != 0) {
                    if (outputs) Files.deleteIfExists(dir.resolve("outputs.tsv"));
                    if (report) Files.deleteIfExists(dir.resolve("run-report.tsv"));
                    Files.deleteIfExists(dir.resolve("review.tsv"));
                    Files.deleteIfExists(dir.resolve("validation.tsv"));
                    Files.deleteIfExists(dir.resolve("task.tsv"));
                    Files.deleteIfExists(dir.resolve("automation.tsv"));
                }
                if (exit[0] == 2 && Set.of("draft","start","rheo-run").contains(action))
                    warnings.add("Check the platform before any retry. A request may have reached the server.");
                String status = switch (exit[0]) { case 0 -> "completed"; case 3 -> "skipped"; default -> "failed"; };
                manifest.put("analysis_status",status);
                Files.writeString(dir.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + exit[0] + "}\n");
                Files.writeString(dir.resolve("WARNINGS.md"),"# Seven Bridges task — " + status + "\n\n"
                        + String.join("\n\n", warnings) + "\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json. Keep reports private.");
            return exit[0];
        } catch (Exception error) {
            if (args[0].equals("outputs")) {
                err.println("FAIL2. Supply --input and a new --out. Use --task alone for local exports or --python "
                        + "with --live eu for a read-only request. See sb-task --help.");
                return 2;
            }
            if (args[0].equals("rheo-report")) {
                err.println("FAIL2. Supply --input and --runs with a new writable --out. Omit all API options. No remote call was made.");
                return 2;
            }
            if (args[0].equals("rheo-validate")) {
                err.println("FAIL2. Use --input with --package or --schema and a new writable --out. No remote call was made.");
                return 2;
            }
            err.println("FAIL2. Check sb-task --help and select a new writable output directory."
                    + " Check remote state before repeating a submission.");
            return 2;
        }
    }

    static Path readable(Map<String,String> opts, String field) throws IOException {
        String raw = opts.get(field);
        if (raw == null || raw.isBlank() || !Files.isRegularFile(Path.of(raw)) || !Files.isReadable(Path.of(raw)))
            throw new NoSuchFileException("Supply a readable file for --" + field + ".");
        return Path.of(raw).toAbsolutePath().normalize();
    }

    private static void execute(Map<String,String> opts, String action, Path dir, Map<String,Object> manifest,
                                List<String> warnings, SevenBridgesOutputs.Request request) throws Exception {
        String permission = switch (action) {
            case "draft" -> "create-draft";
            case "start" -> "start-task";
            case "rheo-run" -> "start-automation";
            default -> null;
        };
        if (!Objects.equals(permission, opts.get("allow")))
            throw new IllegalArgumentException(permission == null ? "Omit --allow for read-only operations."
                    : "Use --allow " + permission + " only for an authorized operation.");
        boolean review = action.equals("review") || action.equals("rheo-review");
        String approved = opts.getOrDefault("reviewed-sha256", "");
        if (opts.containsKey("reviewed-sha256")) {
            if (!Set.of("start", "rheo-run").contains(action) || !approved.matches("[a-f0-9]{64}"))
                throw new IllegalArgumentException("Use --reviewed-sha256 with the lowercase 64-digit review hash only on start or rheo-run.");
            manifest.put("reviewed_sha256", approved);
        } else if (Set.of("start", "rheo-run").contains(action)) {
            warnings.add("UNPINNED SUBMISSION. No review hash supplied. Review deployment settings and inputs manually. "
                    + "Use review or rheo-review before future submissions.");
        }
        if (action.startsWith("rheo-")) {
            warnings.add("RHEO requires an activated account and authorized code package. Keep requests private.");
            if (action.equals("rheo-run"))
                warnings.add("A live run may incur charges. Check the platform before any retry.");
        }
        boolean test = opts.containsKey("test-port") || opts.containsKey("test-ca");
        String port = "", ca = "";
        if (test) {
            port = opts.getOrDefault("test-port","");
            if (opts.containsKey("live") || !port.matches("[1-9][0-9]{3,4}")
                    || Integer.parseInt(port) < 1024 || Integer.parseInt(port) > 65535)
                throw new IllegalArgumentException("Use an isolated loopback test port with --test-ca and no --live.");
            ca = readable(opts,"test-ca").toString();
            warnings.add("LOCAL HTTPS TEST. No hosted platform task was requested.");
        } else {
            if (!"eu".equals(opts.get("live")))
                throw new IllegalArgumentException("Select --live eu only for an authorized EU deployment.");
            if (Objects.toString(System.getenv("SB_AUTH_TOKEN"),"").isBlank())
                throw new NoSuchFileException("Set SB_AUTH_TOKEN privately for your authorized EU project.");
        }
        var file = readable(opts,"input");
        var python = readable(opts,"python");
        if (!Files.isExecutable(python))
            throw new NoSuchFileException("Supply the Python executable with sevenbridges-python 2.11.2.");
        if (Files.size(file) > MAX_REQUEST_BYTES)
            throw new IllegalArgumentException("Use a JSON request of at most 2 MiB containing platform IDs.");
        if (!(manifest.get("input_sha256") instanceof Map<?,?> hashes) || !(hashes.get("input") instanceof String expected))
            throw new IllegalArgumentException("Could not fingerprint the input.");
        Path driver = dir.resolve("task.py");
        Path response = dir.resolve("reply.tmp");
        try {
            try (InputStream in = SevenBridgesTaskCli.class.getResourceAsStream(DRIVER)) {
                if (in == null) throw new IOException("Missing Python bridge");
                Files.copy(in,driver);
            }
            manifest.put("driver_sha256",hash(driver));
            manifest.put("python_sha256",hash(python));
            manifest.put("endpoint", test ? "loopback" : "eu");
            ProcessBuilder builder = new ProcessBuilder(python.toString(),"-I","-B","-X","utf8",
                    driver.toAbsolutePath().toString(),action,file.toString(),expected,port,ca,approved);
            builder.directory(dir.toFile()).redirectOutput(response.toFile()).redirectError(ProcessBuilder.Redirect.DISCARD);
            if (test) builder.environment().remove("SB_AUTH_TOKEN");
            Process child = builder.start();
            try {
                if (!child.waitFor(100, TimeUnit.SECONDS)) throw new IOException("Timeout");
            } finally {
                if (child.isAlive()) child.destroyForcibly().waitFor();
            }
            if (Files.size(response) > (request == null ? 16384 : 32 * 1024 * 1024)) throw new IOException("Unexpected response");
            String reply = Files.readString(response,StandardCharsets.UTF_8);
            if (reply.endsWith("\r\n")) reply = reply.substring(0,reply.length()-2);
            else if (reply.endsWith("\n")) reply = reply.substring(0,reply.length()-1);
            if (child.exitValue() == 3)
                throw new NoSuchFileException("Use a permitted Python environment with sevenbridges-python==2.11.2"
                        + " and private credentials for live use. Skip execution if installation is prohibited.");
            if (child.exitValue() != 0) throw new IllegalArgumentException(switch (reply) {
                case "OUTPUTS" -> "Hold results. Check task status, batch, errors, file references and complete task details.";
                case "PACKAGE" -> "Check the RHEO automation ID, package ID, exact version and archive flag.";
                case "RUN" -> "Check the run identity and associations in RHEO before continuing.";
                case "ARCHIVED" -> "Choose an active package and verify its version.";
                case "SCHEMA" -> "Check deployed names, required flags, types, list items, resource IDs and defaults. Use rheo-validate locally.";
                case "MEMORY" -> "Use an integer memory_limit of 1 to 4000 MB or omit it.";
                case "STATE" -> "Check the returned status or state on the platform.";
                case "APP" -> "Supply an app with its numerical revision.";
                case "FILE" -> "Check supplied and default File or Folder paths for valid platform IDs.";
                case "MISMATCH" -> "Verify task ID, project and exact app revision.";
                case "DRAFT" -> "Use a single DRAFT without errors. Reviewed starts require an explicit false batch flag.";
                case "INPUTS" -> "Draft name or inputs differ. Compare the complete draft including file IDs and array order.";
                case "STALE" -> "Review no longer matches. Inspect the current task or package and repeat the read-only review.";
                case "REVIEW" -> "Use one complete, unambiguous task or package response. Check the deployment before retrying.";
                case "PARTIAL" -> "PARTIAL. Review stopped. Resolve unsupported RHEO input and default types with the deployment owner.";
                case "PRECISION" -> "Check nonfinite or excessively precise JSON numbers before review.";
                case "CHANGED" -> "Request changed. Supply a stable file.";
                case "SERVICE" -> "Check access, account, HTTPS connection and platform availability.";
                default -> "Check JSON, task state, deployment and sb-task --help.";
            });
            if (review) {
                String[] fields = reply.split("\t", -1);
                if (fields.length != 4 || !action.equals(fields[0]) || !fields[1].equals(test ? "loopback" : "eu")
                        || !expected.equals(fields[2]) || !fields[3].matches("[0-9a-f]{64}"))
                    throw new IOException("Unexpected review response");
                Files.writeString(dir.resolve("review.tsv"), "action\tendpoint\trequest_sha256\treview_sha256\n"
                        + reply + "\n", StandardOpenOption.CREATE_NEW);
                warnings.add("READ ONLY. Nothing was submitted. Check data, permissions, settings and cost on the platform. "
                        + "Use the unchanged request and --reviewed-sha256 only after approval.");
                return;
            }
            if (!approved.isEmpty())
                warnings.add("REVIEW MATCHED before submission. This check cannot prevent changes after the final read. "
                        + "Inspect the platform before retrying.");
            if (request != null) {
                SevenBridgesOutputs.writeProjection(request, reply, dir, warnings);
                return;
            }
            if (action.startsWith("rheo-")) {
                SevenBridgesRheo.write(action,reply,dir,warnings);
                return;
            }
            String[] v = reply.split("\t",-1);
            if (v.length != 6 || !v[0].equals(action) || reply.contains("\n") || reply.contains("\r")
                    || !UUID.fromString(v[3]).toString().equals(v[3])
                    || !Set.of("DRAFT","CREATING","QUEUED","RUNNING","COMPLETED","FAILED","ABORTING","ABORTED").contains(v[4]))
                throw new IOException("Unexpected task response");
            Files.writeString(dir.resolve("task.tsv"),"action\tproject\tapp\ttask\tstatus\n"
                    + String.join("\t", Arrays.copyOf(v,5)) + "\n");
            if ("errors".equals(v[5])) warnings.add("TASK ERRORS. Review validation details on the platform.");
            if (Set.of("FAILED","ABORTED").contains(v[4])) warnings.add("REMOTE TASK " + v[4] + ". Review platform logs before reuse.");
            if (Set.of("CREATING","ABORTING").contains(v[4])) {
                warnings.add("TRANSITION IN PROGRESS. Check status again later. Do not repeat the start request.");
            }
            warnings.add("Task state " + v[4] + ". Command completion confirms the API response only."
                    + " Verify the exact workflow revision, inputs and results separately.");
        } finally {
            Files.deleteIfExists(driver);
            Files.deleteIfExists(response);
        }
    }
}
