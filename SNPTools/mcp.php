<?php
/* =====================================================================
 *  mcp.php -- the Maize SNPToolBox MCP server (Model Context Protocol, Streamable HTTP, stateless).
 *
 *  POST <site>/mcp.php   JSON-RPC 2.0: initialize, ping, tools/list, tools/call (prompts/list
 *                        and resources/list answer empty lists; notifications get 202 and no body).
 *  GET  <site>/mcp.php   a short plain-text page: what the server is and how to connect.
 *  OPTIONS               CORS preflight (204).
 *
 *  Same transport as the MaizeGDB MCP (https://beta.maizegdb.org/mcp) so a client configured for
 *  one connects to the other unchanged; the two are meant to be used together: MaizeGDB for gene
 *  records, names, sequences, expression, GO and literature, Maize SNPToolBox for the variants, lines,
 *  passport, traits and curated alleles of the GRIN-linked 2026 release.
 *
 *  Every tool runs tools/snpq.py (one process per call, as processForm.php runs h5_to_vcf.py) and
 *  relays its JSON. This file validates the request (types, enums, caps), limits concurrency and
 *  wall time, and shapes the JSON-RPC answer; the data logic lives in snpq.py, which reuses the
 *  page mirrors of tools/build_snpcurate.py so an answer here agrees with the page.
 *
 *  Configuration (environment, as processForm.php): PYTHON_PATH (default python3 on PATH);
 *  SNPMAIZE_MCP_MAX_CONCURRENT (default 4) simultaneous tool calls, the rest answer 429-style
 *  isError results; SNPMAIZE_MCP_TIMEOUT seconds per call (default 60); SNPMAIZE_SITE the public
 *  URL used in permalinks (default: derived from the request). SNPTOOLS_DEBUG=1 adds the script's
 *  stderr to error results.
 * ===================================================================== */

final class SnpMcp {
  const PROTOCOL_LATEST = '2025-06-18';
  const SERVER_NAME = 'snpmaize';
  const SERVER_TITLE = 'Maize SNPToolBox MCP server';
  const VERSION = '1.0.0';
  const E_PARSE = -32700;
  const E_INVALID_REQUEST = -32600;
  const E_METHOD = -32601;
  const E_PARAMS = -32602;
  const E_INTERNAL = -32603;
  const MAX_BODY = 262144;
  public static $protocols = array('2025-06-18', '2025-03-26', '2024-11-05');

  /* ---- transport ------------------------------------------------------ */
  public static function serve() {
    $method = isset($_SERVER['REQUEST_METHOD']) ? $_SERVER['REQUEST_METHOD'] : 'GET';
    ob_start();                                   // nothing but the answer reaches the client (notices go to the log)
    ini_set('display_errors', '0');
    header('Access-Control-Allow-Origin: *');
    header('Access-Control-Allow-Methods: POST, GET, OPTIONS');
    header('Access-Control-Allow-Headers: Content-Type, Accept, Authorization, Mcp-Session-Id, MCP-Protocol-Version, Last-Event-ID');
    header('Access-Control-Expose-Headers: MCP-Protocol-Version');
    header('Access-Control-Max-Age: 86400');
    header('X-Content-Type-Options: nosniff');
    header('Cache-Control: no-store');
    header('Vary: Accept, Origin');
    if ($method === 'OPTIONS') { ob_end_clean(); http_response_code(204); return; }
    if ($method === 'GET' || $method === 'HEAD') {
      ob_end_clean();
      // A GET asking for text/event-stream (and not a page) is a client opening the server-sent event
      // stream. This server is stateless and has none, which Streamable HTTP says to answer with 405.
      $accept = isset($_SERVER['HTTP_ACCEPT']) ? $_SERVER['HTTP_ACCEPT'] : '';
      if (stripos($accept, 'text/event-stream') !== false && stripos($accept, 'text/html') === false) {
        http_response_code(405);
        header('Allow: POST, GET, OPTIONS');
        header('Content-Type: application/json; charset=utf-8');
        echo json_encode(self::error(null, self::E_INVALID_REQUEST, 'This server opens no event stream; send JSON-RPC requests with POST.'));
        return;
      }
      header('Content-Type: text/plain; charset=utf-8');
      echo self::page();
      return;
    }
    if ($method !== 'POST') {
      ob_end_clean();
      http_response_code(405);
      header('Allow: POST, GET, OPTIONS');
      header('Content-Type: application/json; charset=utf-8');
      echo json_encode(self::error(null, self::E_INVALID_REQUEST, 'Use POST with a JSON-RPC 2.0 body.'));
      return;
    }
    $raw = file_get_contents('php://input', false, null, 0, self::MAX_BODY + 1);
    if (strlen($raw) > self::MAX_BODY) {
      ob_end_clean();
      http_response_code(413);
      header('Content-Type: application/json; charset=utf-8');
      echo json_encode(self::error(null, self::E_INVALID_REQUEST, 'Request body larger than 256 KB.'));
      return;
    }
    $r = self::handleRaw($raw);
    ob_end_clean();
    http_response_code($r['status']);
    header('MCP-Protocol-Version: ' . self::PROTOCOL_LATEST);
    if ($r['body'] !== null) {
      header('Content-Type: application/json; charset=utf-8');
      header('Content-Length: ' . strlen($r['body']));
      echo $r['body'];
    }
  }

  /* A raw body -> {status, body|null}. Batches are answered as batches; notifications alone give 202. */
  public static function handleRaw($raw) {
    $msg = json_decode($raw, true);
    if ($raw === '' || $msg === null && json_last_error() !== JSON_ERROR_NONE) {
      return array('status' => 400, 'body' => json_encode(self::error(null, self::E_PARSE, 'Body is not JSON.')));
    }
    $batch = is_array($msg) && array_keys($msg) === range(0, count($msg) - 1) && count($msg) > 0;
    $items = $batch ? $msg : array($msg);
    if (count($items) > 20) {
      return array('status' => 400, 'body' => json_encode(self::error(null, self::E_INVALID_REQUEST, 'At most 20 requests per batch.')));
    }
    $out = array();
    foreach ($items as $m) {
      $res = self::handle($m);
      if ($res !== null) $out[] = $res;
    }
    if (!count($out)) return array('status' => 202, 'body' => null);
    return array('status' => 200, 'body' => json_encode($batch ? $out : $out[0], JSON_UNESCAPED_SLASHES | JSON_UNESCAPED_UNICODE));
  }

  /* One message -> one response array, or null for a notification. */
  public static function handle($m) {
    if (!is_array($m) || !isset($m['jsonrpc']) || $m['jsonrpc'] !== '2.0' || !isset($m['method']) || !is_string($m['method'])) {
      return self::error(is_array($m) && isset($m['id']) ? $m['id'] : null, self::E_INVALID_REQUEST, 'Not a JSON-RPC 2.0 request.');
    }
    $id = array_key_exists('id', $m) ? $m['id'] : null;
    $notification = !array_key_exists('id', $m);
    $params = isset($m['params']) && is_array($m['params']) ? $m['params'] : array();
    if (strpos($m['method'], 'notifications/') === 0) return null;
    switch ($m['method']) {
      case 'initialize':
        $asked = isset($params['protocolVersion']) ? (string) $params['protocolVersion'] : '';
        $version = in_array($asked, self::$protocols, true) ? $asked : self::PROTOCOL_LATEST;
        $result = array(
          'protocolVersion' => $version,
          'capabilities' => array('tools' => array('listChanged' => false), 'prompts' => array('listChanged' => false),
                                  'resources' => array('subscribe' => false, 'listChanged' => false)),
          'serverInfo' => array('name' => self::SERVER_NAME, 'title' => self::SERVER_TITLE, 'version' => self::VERSION),
          'instructions' => self::instructions());
        break;
      case 'ping': $result = new stdClass(); break;
      case 'tools/list': $result = array('tools' => self::toolList()); break;
      case 'tools/call': return $notification ? null : self::toolsCall($id, $params);
      case 'prompts/list': $result = array('prompts' => array()); break;
      case 'resources/list': $result = array('resources' => array()); break;
      case 'resources/templates/list': $result = array('resourceTemplates' => array()); break;
      case 'logging/setLevel': $result = new stdClass(); break;
      default:
        return $notification ? null : self::error($id, self::E_METHOD, 'Method not found: ' . $m['method']);
    }
    return $notification ? null : array('jsonrpc' => '2.0', 'id' => $id, 'result' => $result);
  }

  private static function error($id, $code, $message, $data = null) {
    $e = array('code' => $code, 'message' => $message);
    if ($data !== null) $e['data'] = $data;
    return array('jsonrpc' => '2.0', 'id' => $id, 'error' => $e);
  }

  /* ---- tools/call ------------------------------------------------------ */
  private static function toolsCall($id, $params) {
    $name = isset($params['name']) ? (string) $params['name'] : '';
    $args = isset($params['arguments']) && is_array($params['arguments']) ? $params['arguments'] : array();
    $tools = self::tools();
    if (!isset($tools[$name])) return self::error($id, self::E_PARAMS, 'Unknown tool: ' . $name);
    $t0 = microtime(true);
    $isError = false;
    try {
      $clean = self::validate($tools[$name], $args);
      $payload = self::runQuery($name, $clean);
      if (!isset($payload['ok']) || !$payload['ok']) {
        $isError = true;
        $err = isset($payload['error']) && is_array($payload['error']) ? $payload['error'] : array('code' => 'internal', 'message' => 'The query failed.');
        $payload = array('ok' => false, 'tool' => $name, 'error' => $err);
      } else {
        unset($payload['ok']);
        $payload = array_merge(array('ok' => true, 'tool' => $name), $payload);
      }
    } catch (SnpMcpToolError $e) {
      $isError = true;
      $payload = array('ok' => false, 'tool' => $name, 'error' => array('code' => $e->kind, 'message' => $e->getMessage()));
      if ($e->extra) $payload['error'] = array_merge($payload['error'], $e->extra);
    }
    $ms = (int) round((microtime(true) - $t0) * 1000);
    self::log(array('event' => 'tools/call', 'tool' => $name, 'ok' => !$isError, 'ms' => $ms, 'args' => self::logArgs($args)));
    $text = json_encode($payload, JSON_UNESCAPED_SLASHES | JSON_UNESCAPED_UNICODE | JSON_PRETTY_PRINT);
    if ($text === false) {
      $isError = true;
      $payload = array('ok' => false, 'tool' => $name, 'error' => array('code' => 'internal', 'message' => 'The answer could not be encoded.'));
      $text = json_encode($payload);
    }
    return array('jsonrpc' => '2.0', 'id' => $id, 'result' => array(
      'content' => array(array('type' => 'text', 'text' => $text)),
      'structuredContent' => $payload,
      'isError' => $isError));
  }

  /* Run tools/snpq.py for one call: concurrency gate, wall-time limit, JSON back. */
  private static function runQuery($name, $args) {
    $root = __DIR__;
    $script = $root . '/tools/snpq.py';
    if (!is_file($script)) throw new SnpMcpToolError('unavailable', 'The query library (tools/snpq.py) is not installed.');
    $python = getenv('PYTHON_PATH'); if (!$python) $python = 'python3';
    $max = (int) getenv('SNPMAIZE_MCP_MAX_CONCURRENT'); if ($max < 1) $max = 4;
    $timeout = (float) getenv('SNPMAIZE_MCP_TIMEOUT'); if ($timeout <= 0) $timeout = 60.0;
    $slot = self::acquireSlot($max);
    if ($slot === null) throw new SnpMcpToolError('busy', 'The server is answering ' . $max . ' queries already; try again in a few seconds.', array('retry_after_s' => 3));
    $req = json_encode(array('tool' => $name, 'args' => $args, 'site' => self::siteUrl()), JSON_UNESCAPED_SLASHES | JSON_UNESCAPED_UNICODE);
    $errf = tempnam(sys_get_temp_dir(), 'snpq');
    $spec = array(0 => array('pipe', 'r'), 1 => array('pipe', 'w'), 2 => array('file', $errf, 'w'));   // child reads 0, writes 1 and 2
    $env = array();
    // SYSTEMROOT/WINDIR/TEMP/TMP: a Windows Python cannot start without SYSTEMROOT (absent on Linux, so a no-op there)
    foreach (array('PATH', 'HOME', 'LANG', 'LC_ALL', 'TMPDIR', 'HDF5_USE_FILE_LOCKING', 'SNPTOOLS_VCF_TTL_HOURS', 'SNPTOOLS_DOWNLOAD_MAX_MB', 'SNPTOOLS_DOWNLOAD_MAX_FILES', 'SNPTOOLS_DOWNLOAD_GRACE_S', 'SNPTOOLS_DOWNLOAD_MIN_FREE_MB', 'SNPMAIZE_GENOTYPES_MAX_CELLS', 'SYSTEMROOT', 'WINDIR', 'TEMP', 'TMP') as $k) { $v = getenv($k); if ($v !== false) $env[$k] = $v; }
    $env['PYTHONIOENCODING'] = 'utf-8';
    $env['SNPQ_TIMEOUT'] = (string) $timeout;         // the library stops itself at the budget and answers {"error": {"code": "timeout"}}
    if (!isset($env['HDF5_USE_FILE_LOCKING'])) $env['HDF5_USE_FILE_LOCKING'] = 'FALSE';
    @set_time_limit((int) $timeout + 30);
    $proc = proc_open(escapeshellarg($python) . ' -I ' . escapeshellarg($script), $spec, $pipes, $root, $env);
    if (!is_resource($proc)) { self::releaseSlot($slot); @unlink($errf); throw new SnpMcpToolError('unavailable', 'The query process could not be started.'); }
    fwrite($pipes[0], $req); fclose($pipes[0]);
    $out = stream_get_contents($pipes[1]); fclose($pipes[1]);
    $code = proc_close($proc);
    $err = (string) @file_get_contents($errf); @unlink($errf);
    self::releaseSlot($slot);
    $json = json_decode($out, true);
    if (!is_array($json)) {
      self::log(array('event' => 'snpq_failed', 'tool' => $name, 'exit' => $code, 'stderr' => substr($err, -2000)));
      $extra = getenv('SNPTOOLS_DEBUG') === '1' ? array('stderr' => substr($err, -2000), 'exit' => $code) : array();
      throw new SnpMcpToolError('internal', 'The query failed on the server (exit ' . $code . ').', $extra);
    }
    return $json;
  }

  /* Up to $max calls at once: the first free of $max lock files (non-blocking flock). */
  private static function acquireSlot($max) {
    $dir = sys_get_temp_dir();
    for ($i = 0; $i < $max; $i++) {
      $fh = @fopen($dir . '/snpmaize-mcp-slot-' . $i . '.lock', 'c');
      if (!$fh) continue;
      if (flock($fh, LOCK_EX | LOCK_NB)) return $fh;
      fclose($fh);
    }
    return null;
  }

  private static function releaseSlot($fh) { if ($fh) { flock($fh, LOCK_UN); fclose($fh); } }

  /* The public URL of the site for permalinks: SNPMAIZE_SITE, else this request's scheme, host and folder. */
  public static function siteUrl() {
    $s = getenv('SNPMAIZE_SITE');
    if ($s) return rtrim($s, '/') . '/';
    if (empty($_SERVER['HTTP_HOST'])) return '';
    $https = (!empty($_SERVER['HTTPS']) && $_SERVER['HTTPS'] !== 'off')
          || (!empty($_SERVER['HTTP_X_FORWARDED_PROTO']) && $_SERVER['HTTP_X_FORWARDED_PROTO'] === 'https');
    $host = preg_replace('/[^A-Za-z0-9.:\-\[\]]/', '', $_SERVER['HTTP_HOST']);
    $dir = isset($_SERVER['SCRIPT_NAME']) ? rtrim(str_replace('\\', '/', dirname($_SERVER['SCRIPT_NAME'])), '/') : '';
    return ($https ? 'https' : 'http') . '://' . $host . $dir . '/';
  }

  /* ---- argument validation (types, enums, caps; the library re-checks and reports) ---- */
  private static function validate($tool, $args) {
    $schema = $tool['inputSchema'];
    $props = isset($schema['properties']) ? $schema['properties'] : array();
    $clean = array();
    foreach ($args as $k => $v) {
      if (!isset($props[$k])) throw new SnpMcpToolError('invalid_params', 'Unknown argument "' . $k . '" for ' . $tool['name'] . '; it takes ' . implode(', ', array_keys($props)) . '.');
      if ($v === null) continue;
      $p = $props[$k];
      $type = isset($p['type']) ? $p['type'] : 'string';
      if ($type === 'integer') {
        if (!is_int($v) && !(is_string($v) && preg_match('/^-?\d+$/', trim($v))) && !(is_float($v) && floor($v) == $v)) throw new SnpMcpToolError('invalid_params', $k . ': an integer is required.');
        $v = (int) $v;
        if (isset($p['minimum']) && $v < $p['minimum']) throw new SnpMcpToolError('invalid_params', $k . ': at least ' . $p['minimum'] . '.');
        if (isset($p['maximum']) && $v > $p['maximum']) throw new SnpMcpToolError('too_large', $k . ': at most ' . $p['maximum'] . '.');
      } elseif ($type === 'number') {
        if (!is_numeric($v)) throw new SnpMcpToolError('invalid_params', $k . ': a number is required.');
        $v = (float) $v;
      } elseif ($type === 'boolean') {
        if (is_string($v)) $v = in_array(strtolower(trim($v)), array('1', 'true', 'yes'), true);
        $v = (bool) $v;
      } elseif ($type === 'array') {
        if (is_string($v)) $v = preg_split('/[,\n;]+/', $v, -1, PREG_SPLIT_NO_EMPTY);
        if (!is_array($v)) throw new SnpMcpToolError('invalid_params', $k . ': a list is required.');
        $v = array_values(array_filter(array_map(function ($x) { return is_scalar($x) ? trim((string) $x) : ''; }, $v), 'strlen'));
        if (isset($p['maxItems']) && count($v) > $p['maxItems']) throw new SnpMcpToolError('too_large', $k . ': at most ' . $p['maxItems'] . ' items.');
        if (isset($p['items']['enum'])) foreach ($v as $x) if (!in_array($x, $p['items']['enum'], true)) throw new SnpMcpToolError('invalid_params', $k . ': each item one of ' . implode(', ', $p['items']['enum']) . '.');
      } else {
        if (!is_scalar($v)) throw new SnpMcpToolError('invalid_params', $k . ': a string is required.');
        $v = trim((string) $v);
        if (strlen($v) > 4000) throw new SnpMcpToolError('too_large', $k . ': at most 4000 characters.');
        if ($v === '') continue;
        if (isset($p['enum']) && !in_array($v, $p['enum'], true)) throw new SnpMcpToolError('invalid_params', $k . ': one of ' . implode(', ', $p['enum']) . '.');
      }
      $clean[$k] = $v;
    }
    foreach ((isset($schema['required']) ? $schema['required'] : array()) as $k) {
      if (!isset($clean[$k])) throw new SnpMcpToolError('invalid_params', $tool['name'] . ' needs "' . $k . '".');
    }
    if (isset($tool['oneOfArgs'])) {
      $have = 0; foreach ($tool['oneOfArgs'] as $k) if (isset($clean[$k])) $have++;
      if (!$have) throw new SnpMcpToolError('invalid_params', $tool['name'] . ' needs one of ' . implode(', ', $tool['oneOfArgs']) . '.');
    }
    return $clean;
  }

  /* ---- the tools ------------------------------------------------------ */
  private static function str($d, $extra = array()) { return array_merge(array('type' => 'string', 'description' => $d), $extra); }
  private static function int($d, $min, $max, $extra = array()) { return array_merge(array('type' => 'integer', 'description' => $d, 'minimum' => $min, 'maximum' => $max), $extra); }
  private static function bool($d) { return array('type' => 'boolean', 'description' => $d); }
  private static function lst($d, $max, $extra = array()) { return array_merge(array('type' => 'array', 'items' => array('type' => 'string'), 'description' => $d, 'maxItems' => $max), $extra); }
  private static function ro($extra = array()) { return array_merge(array('readOnlyHint' => true, 'destructiveHint' => false, 'idempotentHint' => true, 'openWorldHint' => false), $extra); }

  public static function tools() {
    static $tools = null;
    if ($tools !== null) return $tools;
    $ds = self::str('Variant set: zmgrin2026_imp (Imputed, default: every line called at every site) or zmgrin2026_hq (High Quality subset of the same sites).', array('enum' => array('zmgrin2026_imp', 'zmgrin2026_hq')));
    $gene = self::str('B73 v5 gene model id (Zm00001eb175150; a transcript id like Zm00001eb175150_T001 is accepted) or a symbol from the SNPCurate registry (tga1, su1). Other names: resolve them first with the MaizeGDB MCP (maizegdb_resolve).');
    $region = self::str('Region on B73 v5 as chr:start-end, e.g. chr4:46640000-46660000 (commas allowed). At most 250,000 bp per call.');
    $flank = self::int('Base pairs added on each side of the gene (0-50,000; default 0).', 0, 50000);
    $limit = self::int('Rows to return (default 100, at most 500).', 1, 500);
    $defs = array(
      array('name' => 'snpmaize_datasets', 'title' => 'Maize SNPToolBox: release, datasets and conventions',
        'description' => 'What Maize SNPToolBox holds and how to ask: the GRIN-linked 2026 release (933 lines, 46 M B73 v5 sites), the two variant sets, the site-QC codes and rule, the line-QC classes, the per-site AI scores and the composite/tier calibration, the SNPCurate registry counts, the trait keys (GRIN descriptors and published traits, with the compilations they come from), the GWAS studies, the per-call caps and the name conventions. Call once before the other tools when unsure.',
        'inputSchema' => array('type' => 'object', 'properties' => new stdClass()), 'annotations' => self::ro()),
      array('name' => 'snpmaize_lines', 'title' => 'Find lines by passport or trait',
        'description' => 'Lines of the panel that match passport facets (subpopulation, country, state, NAM/MAP/WiDiv panel, kernel type, improvement status, era, species), a name query (id, line name, GRIN accession) and/or a trait (GRIN descriptor or published trait) with a value or range. Returns the matching lines with line QC, facet counts of the match and, with a trait, the descriptor\'s panel-wide distribution. A trait without a value just describes the descriptor.',
        'inputSchema' => array('type' => 'object', 'properties' => array(
          'query' => self::str('Text matched against line id, name, GRIN accession (PI 550473) and genotype id; exact names come first.'),
          'pedigree' => self::bool('Also match the query against pedigrees (default false).'),
          'subpop' => self::str('Subpopulation: SS, NSS, IDT, Tropical, Mixed, Broad origin-public, Landrace, Popcorn, Sweet, Z.parviglumis ...'),
          'country' => self::str('Country of origin, e.g. Mexico.'), 'state' => self::str('US state of origin.'),
          'panel' => self::str('Membership: NAM, MAP or WiDiv.', array('enum' => array('NAM', 'MAP', 'WiDiv'))),
          'kernel_type' => self::str('Dent, Semident, Semiflint, Flint, Pop, Sweet, Floury, Waxy ...'),
          'improvement' => self::str('Improvement status, e.g. Breeding material, Landrace, Cultivar.'),
          'era' => self::str('PublicBreeding, Landrace, ExPVP ...'), 'species' => self::str('Z.mays, Z.parviglumis ...'),
          'trait' => self::str('GRIN descriptor or published trait, by key or name (KERNEL-WEIGHT-1000, Plant Height, Kernel Type, Mural2022.Silking_A); snpmaize_datasets lists the keys.'),
          'trait_value' => self::str('For coded descriptors: the code or its label (Flint, Red).'),
          'trait_min' => array('type' => 'number', 'description' => 'For numeric traits: lowest accepted value (the GRIN mean, or the published value). Also for coded scores on a numeric scale (GRAY-LEAF-SPOT 1-9): lowest accepted code. Not for nominal codes (use trait_value).'),
          'trait_max' => array('type' => 'number', 'description' => 'For numeric traits: highest accepted value (the GRIN mean, or the published value). Also for coded scores on a numeric scale (GRAY-LEAF-SPOT 1-9): highest accepted code. Not for nominal codes (use trait_value).'),
          'limit' => self::int('Lines to return (default 50, at most 200).', 1, 200))),
        'annotations' => self::ro()),
      array('name' => 'snpmaize_line', 'title' => 'One line: passport, traits, QC',
        'description' => 'Everything Maize SNPToolBox knows about one line: passport (GRIN accession, origin, pedigree, subpopulation, panels), every GRIN trait observation decoded, its published trait values with their studies, its line QC, whether it is a NAM founder, and the curated (SNPCurate) alleles it carries, with permalinks.',
        'inputSchema' => array('type' => 'object', 'properties' => array(
          'line' => self::str('Line id (ZmG_B73), name (B73, Mo17, CML 103), GRIN accession (PI 550473) or genotype id (ZmG:B73).')), 'required' => array('line')),
        'annotations' => self::ro()),
      array('name' => 'snpmaize_variants', 'title' => 'Variants in a gene or region',
        'description' => 'The variant sites of a gene or a region with consequence, amino-acid change, SnpEff impact, the per-site AI scores (PlantCAD1/2, Evo2, ESM1/2/3/C), the composite z-score, percentile and priority tier, MAF, LD max R², carrier counts and site QC. Filter by consequence class, minimum tier, QC set and MAF; optionally restrict to sites where given lines carry the alternate allele (and see their genotypes). Sorted most damaging first by default; counts cover the whole window even when rows are capped.',
        'inputSchema' => array('type' => 'object', 'properties' => array(
          'gene' => $gene, 'region' => $region, 'flank' => $flank, 'dataset' => $ds,
          'consequence' => self::lst('Keep these classes only: missense, lof (stop gained, frameshift, start/stop lost), splice, indel (in-frame), syn, other.', 6, array('items' => array('type' => 'string', 'enum' => array('missense', 'lof', 'splice', 'indel', 'syn', 'other')))),
          'tier' => self::str('Keep this priority tier and above: TOP (top 5 % of the composite, or a severe consequence), HIGH (top 25 %), MODERATE (top 80 %), LOW (all).', array('enum' => array('TOP', 'HIGH', 'MODERATE', 'LOW'))),
          'qc' => self::str('Site-QC set: usable (PASS or HET_ELEVATED, default), pass (PASS only) or all.', array('enum' => array('usable', 'pass', 'all'))),
          'min_maf' => array('type' => 'number', 'description' => 'Lowest minor-allele frequency kept.'),
          'lines' => self::lst('Keep only sites where at least one of these lines carries the alternate allele; their genotypes are reported per site (at most 100 names).', 100),
          'gene_only' => self::bool('With a gene: keep only sites annotated to that gene (default true).'),
          'sort' => self::str('composite (most damaging first, default), position or maf.', array('enum' => array('composite', 'position', 'maf'))),
          'limit' => $limit)),
        'oneOfArgs' => array('gene', 'region'), 'annotations' => self::ro()),
      array('name' => 'snpmaize_gene', 'title' => 'Gene summary',
        'description' => 'One gene at a glance: B73 v5 coordinates, how many sites it has by QC and consequence class, the coding-site tier counts, the TOP/HIGH variants, its SNPCurate registry alleles, significant GWAS hits within 10 kb, whether protein site annotations exist, and permalinks to SNPFunction, SNPFold, SNPGeo, PanEffect and the MaizeGDB gene record.',
        'inputSchema' => array('type' => 'object', 'properties' => array('gene' => $gene, 'dataset' => $ds), 'required' => array('gene')),
        'annotations' => self::ro()),
      array('name' => 'snpmaize_carriers', 'title' => 'Who carries a variant',
        'description' => 'One site: its annotation and scores, genotype counts, the lines homozygous and heterozygous for the alternate allele (with passport), the breakdown by subpopulation and country, B73\'s genotype, the carriers\' line QC, the registry entry if it is a curated allele, and optionally the mean of a GRIN or published trait by genotype class.',
        'inputSchema' => array('type' => 'object', 'properties' => array(
          'site' => self::str('chr:pos or chr:pos:ref:alt on B73 v5, e.g. chr4:46648374:C:G.'),
          'curated' => self::str('A SNPCurate registry id (SC0001) instead of a site.'),
          'ref' => self::str('Reference allele, when chr:pos alone is ambiguous.'), 'alt' => self::str('Alternate allele.'),
          'dataset' => $ds,
          'trait' => self::str('GRIN descriptor or published trait to summarise by genotype class (numeric: means; coded: counts).'),
          'limit' => self::int('Carrier names per class (default 50, at most 200; 0 for counts only).', 0, 200))),
        'oneOfArgs' => array('site', 'curated'), 'annotations' => self::ro()),
      array('name' => 'snpmaize_curated', 'title' => 'SNPCurate registry',
        'description' => 'Published, curated maize alleles (SNPCurate): one record by id with its sources, note, expected and observed carriers, favorable allele and scores; or the list filtered by gene/symbol, text (trait, label, note), mark (gold = published causal change at a site of this release; silver = published variant or marker at a site; white = published variant not in this marker set) and role.',
        'inputSchema' => array('type' => 'object', 'properties' => array(
          'id' => self::str('Registry id, e.g. SC0001.'), 'gene' => self::str('Gene id or symbol.'),
          'query' => self::str('Text matched against symbol, gene, label, trait, note and role.'),
          'mark' => self::str('gold, silver or white.', array('enum' => array('gold', 'silver', 'white'))),
          'role' => self::str('causal, proposed, allele, associated, lead_snp or marker.'),
          'limit' => self::int('Entries to return (default 50, at most 200).', 1, 200))),
        'annotations' => self::ro()),
      array('name' => 'snpmaize_alleles', 'title' => 'Allele passport of lines',
        'description' => 'Genotypes of chosen lines at chosen sites: registry ids (SC0001) and/or chr:pos[:ref:alt] sites, for named lines or the 26 NAM founders. For curated sites with a favorable allele, says per line whether it carries it (yes/het/no). Mirrors the "Your lines" panel of SNPCurate; the permalinks open it.',
        'inputSchema' => array('type' => 'object', 'properties' => array(
          'lines' => self::lst('Line names, ids or GRIN accessions (at most 100).', 100),
          'founders' => self::bool('Use the 26 NAM founders as the lines.'),
          'sites' => self::lst('Registry ids and/or chr:pos:ref:alt sites (at most 50).', 50), 'dataset' => $ds),
        'required' => array('sites')), 'oneOfArgs' => array('lines', 'founders'), 'annotations' => self::ro()),
      array('name' => 'snpmaize_similarity', 'title' => 'Identity-by-state between lines',
        'description' => 'Genome-wide: the lines most and least similar to a focal line from the precomputed IBS matrix (all sites or SNPs only), optionally within a named subset, or all pairs among up to 100 named lines. In a gene or region: IBS computed from the genotypes, on usable sites unless qc=all (as SNPCompare\'s region scope), for a focal line against the panel or a subset, or all pairs among up to 100 named lines.',
        'inputSchema' => array('type' => 'object', 'properties' => array(
          'line' => self::str('Focal line.'), 'lines' => self::lst('Lines to compare (subset, or all pairs when no focal line is given; at most 100).', 100),
          'gene' => $gene, 'region' => $region, 'flank' => $flank, 'dataset' => $ds,
          'mode' => self::str('genome (default without a gene/region) or region.', array('enum' => array('genome', 'region'))),
          'sites' => self::str('Genome-wide matrix: all (default) or snp.', array('enum' => array('all', 'snp'))),
          'qc' => self::str('Gene or region: usable sites (default, as SNPCompare\'s region scope) or all sites.', array('enum' => array('usable', 'all'))),
          'top' => self::int('Most-similar lines to return (default 20, at most 100).', 1, 100))),
        'oneOfArgs' => array('line', 'lines'), 'annotations' => self::ro()),
      array('name' => 'snpmaize_tree', 'title' => 'Identity-by-state tree (Newick) and distance matrix',
        'description' => 'The tree SNPTree builds, as text to take elsewhere: a UPGMA (rooted, default) or neighbour-joining (unrooted) tree in Newick, with leaves named by line id, the leaves\' names and passport, and the pairwise distance matrix (inline for up to 100 lines; past that, CSV and PHYLIP download links that expire after a day). In a gene or region (up to 10 Mb): distances from the genotypes, mean |g1 - g2| / 2 over the sites called in both lines, on usable sites (PASS, HET_ELEVATED) unless qc=all, as on the page. Genome-wide (no gene or region): 1 - the precomputed IBS similarity SNPCompare reads. Lines: named (any number), the 26 NAM founders, or, given neither, every line of the dataset.',
        'inputSchema' => array('type' => 'object', 'properties' => array(
          'lines' => self::lst('Lines to place in the tree (names, ids or GRIN accessions). Omit for every line.', 1000),
          'founders' => self::bool('Use the 26 NAM founders as the lines.'),
          'gene' => $gene, 'region' => self::str('Region on B73 v5 as chr:start-end, e.g. chr10:3000000-8000000 (commas allowed). At most 10,000,000 bp for a tree.'),
          'flank' => $flank, 'dataset' => $ds,
          'mode' => self::str('genome (default without a gene/region) or region.', array('enum' => array('genome', 'region'))),
          'method' => self::str('upgma (default, rooted) or nj (neighbour-joining, unrooted).', array('enum' => array('upgma', 'nj'))),
          'qc' => self::str('Region trees: usable (default, as SNPTree) or all sites.', array('enum' => array('usable', 'all'))),
          'sites' => self::str('Genome-wide matrix: all (default) or snp.', array('enum' => array('all', 'snp'))),
          'matrix' => self::bool('Include the distance matrix (default true): inline for up to 100 lines, else as CSV and PHYLIP download links.'))),
        'annotations' => self::ro()),
      array('name' => 'snpmaize_genotypes', 'title' => 'Genotypes in bulk: the SNPVersity VCF',
        'description' => 'The genotype table SNPVersity builds for a gene or region and a set of lines, as a gzipped VCF download (the same file the page builds: every site, genotypes 0/0, 1/0, 1/1, ./., and INFO with the annotations, AI scores and NHET/NHOM/SITEQC). Any region length, up to 200,000,000 genotypes (sites x lines) per call: the whole panel over about 15 Mb, or 100 lines over a whole chromosome. Small requests (up to 20,000 genotypes) also answer inline, one character per line per site. Lines: named (any number), the 26 NAM founders, or, given neither, every line. The link lasts up to a day.',
        'inputSchema' => array('type' => 'object', 'properties' => array(
          'gene' => $gene, 'region' => self::str('Region on B73 v5 as chr:start-end, e.g. chr10:3000000-8000000 (commas allowed). Any length, within the genotype cap.'),
          'flank' => $flank, 'dataset' => $ds,
          'lines' => self::lst('Lines (names, ids or GRIN accessions). Omit for every line.', 1000),
          'founders' => self::bool('Use the 26 NAM founders as the lines.'),
          'vcf' => self::bool('Write the VCF file (default true). False answers inline only, for up to 20,000 genotypes.'))),
        'oneOfArgs' => array('gene', 'region'), 'annotations' => self::ro()),
      array('name' => 'snpmaize_structure', 'title' => 'Coding variants on the protein structure (SNPFold)',
        'description' => 'SNPFold\'s per-variant readout for a gene with a structure model: for each missense, loss-of-function and in-frame indel variant, its residue and reference amino acid, the Pfam domain or region it falls in, the model\'s local pLDDT confidence, secondary structure, IUPred2A disorder and ANCHOR2 binding scores, the InterProScan sites at that residue, the composite AI score and tier, and SNPFold\'s interpretation. Also the model (AlphaFold2, Boltz2 or ESMFold), its length, mean pLDDT and domains; tracks=true adds the per-residue pLDDT, secondary structure, disorder and ANCHOR2 arrays. Usable sites by default, as SNPFold\'s "Usable alleles only".',
        'inputSchema' => array('type' => 'object', 'properties' => array(
          'gene' => $gene, 'dataset' => $ds,
          'model' => self::str('best (default: AlphaFold2, else Boltz2, else ESMFold, as SNPFold), alphafold, boltz or esmfold.', array('enum' => array('best', 'alphafold', 'boltz', 'esmfold'))),
          'qc' => self::str('usable (default, as SNPFold) or all sites.', array('enum' => array('usable', 'all'))),
          'residue' => self::int('Only the variants at this residue.', 1, 100000),
          'tracks' => self::bool('Add the per-residue pLDDT, secondary structure, disorder, ANCHOR2 and sequence (default false).'),
          'limit' => $limit)),
        'required' => array('gene'), 'annotations' => self::ro()),
      array('name' => 'snpmaize_geo', 'title' => 'Where each allele is found (SNPGeo)',
        'description' => 'SNPGeo\'s statistics, the numbers behind its maps: for one site (or curated id), or every site of a gene or region, the lines of each country of origin and, within it, each GRIN state (U.S. states, Canadian provinces, Mexican states and others), with the lines known from the place (total), those genotyped (called), carriers and heterozygotes, and the three map measures: carriers / total, carriers / called (the default map) and the alternative-allele frequency over called alleles. One site also lists the carrier lines of each country and state. Every line of the dataset is counted, as SNPGeo\'s gene search; nothing is hidden by site QC.',
        'inputSchema' => array('type' => 'object', 'properties' => array(
          'site' => self::str('chr:pos or chr:pos:ref:alt on B73 v5, e.g. chr4:46648374:C:G.'),
          'curated' => self::str('SNPCurate registry id, e.g. SC0001.'), 'ref' => self::str('Reference allele, to pick among records at one position.'),
          'alt' => self::str('Alternative allele, to pick among records at one position.'),
          'gene' => $gene, 'region' => $region, 'flank' => $flank, 'dataset' => $ds,
          'states' => self::bool('Include the per-state breakdown (default true).'),
          'limit' => self::int('One site: carrier lines listed per country and state (default 50, at most 200). A gene or region: sites returned (default 100, at most 500).', 0, 500))),
        'oneOfArgs' => array('site', 'curated', 'gene', 'region'), 'annotations' => self::ro()),
      array('name' => 'snpmaize_gwas', 'title' => 'GWAS hits',
        'description' => 'GWAS results carried by GWAS Explorer: published studies (Tibbs-Cortes et al. 2024 NAM flowering, yield-component and morphology traits, on phenotypes originally measured by Hung et al. 2012a/b; each lists its phenotype_source) and GRIN traits (source "GRIN traits": Maize SNPToolBox\'s own GWAS of binary GRIN descriptors, kernel color and cob color, on this release\'s MAP and WiDiv lines; no publication yet). With no arguments: the study list. With a gene (±10 kb by default) or region, and optionally a study or trait: the hits there, significant by each study\'s published threshold (GRIN traits: SimpleM, alpha 0.05) unless threshold or significant_only say otherwise. With a study alone: its top hits genome-wide. Hits carry p for the published studies and p_spa (saddlepoint-corrected) with q (FDR) and n for the GRIN traits. Positions are B73 v5; the NAM GWAS was run on RILs, not on the lines here.',
        'inputSchema' => array('type' => 'object', 'properties' => array(
          'gene' => $gene, 'region' => $region, 'flank' => self::int('Base pairs around the gene (default 10,000; at most 50,000).', 0, 50000),
          'study' => self::str('Study id (tibbscortes2024_nam_dta_intcp) or a distinctive part of it.'),
          'trait' => self::str('Trait or category text, e.g. Days to Anthesis, Flowering Time.'),
          'significant_only' => self::bool('Only hits at or below the study threshold (default true).'),
          'threshold' => self::str('Which threshold decides significance: default (each study\'s published one; GRIN traits SimpleM), simplem, bonferroni (alpha over the effective / total marker count) or fdr (q <= alpha; GRIN traits only).', array('enum' => array('default', 'simplem', 'bonferroni', 'fdr'))),
          'alpha' => array('type' => 'number', 'description' => 'Alpha for threshold simplem, bonferroni or fdr (default 0.05).', 'exclusiveMinimum' => 0, 'exclusiveMaximum' => 1),
          'limit' => $limit)),
        'annotations' => self::ro()),
    );
    $tools = array();
    foreach ($defs as $d) $tools[$d['name']] = $d;
    return $tools;
  }

  public static function toolList() {
    $out = array();
    foreach (self::tools() as $t) {
      $out[] = array('name' => $t['name'], 'title' => $t['title'], 'description' => $t['description'],
                     'inputSchema' => $t['inputSchema'], 'annotations' => $t['annotations']);
    }
    return $out;
  }

  public static function instructions() {
    return "Maize SNPToolBox is MaizeGDB's variant browser for the GRIN-linked 2026 release: 933 maize lines, each a USDA GRIN accession, "
         . "called at 46 million B73 v5 sites, with per-site AI damage scores (PlantCAD, Evo2, ESM), site QC, GRIN passport and trait "
         . "descriptors, published trait values (372 traits from 29 studies), a registry of published alleles (SNPCurate), genome-wide identity-by-state, published GWAS and GWAS of GRIN traits. "
         . "Coordinates are 1-based on B73 v5 (chr1..chr10). Start with snpmaize_datasets when unsure what a field means. "
         . "Genes are B73 v5 ids (Zm00001eb...); turn a gene name into an id with the MaizeGDB MCP (maizegdb_resolve, maizegdb_record) "
         . "at " . 'https://beta.maizegdb.org/mcp' . ", then query here. Lines resolve by id, name or GRIN accession. "
         . "Answers are capped (regions up to 250 kb, 500 rows, 100 lines); counts in an answer cover the whole window even when rows are cut. "
         . "Every answer carries `links`: permalinks that open the same view on the site; give them to the user. "
         . "Damage scores and tiers are predictions, not phenotypes; SNPCurate gold marks are the published causal changes. "
         . "Trait means by genotype describe this panel and are not association tests.";
  }

  private static function page() {
    $site = self::siteUrl();
    $names = array_keys(self::tools());
    return self::SERVER_TITLE . " " . self::VERSION . "\n\n"
      . "A Model Context Protocol server (JSON-RPC 2.0 over HTTP, stateless) for the Maize SNPToolBox.\n"
      . "Connect an MCP client to this URL (POST). Tools: " . implode(', ', $names) . ".\n\n"
      . "Site: " . ($site ? $site : '(this host)') . "\nDocumentation: " . ($site ? $site : '') . "MCP.md\nCompanion server for gene records, names, sequences, expression, GO and literature: https://beta.maizegdb.org/mcp\n\n"
      . "Try:  curl -s -X POST -H 'Content-Type: application/json' " . ($site ? $site . 'mcp.php' : 'mcp.php')
      . " -d '{\"jsonrpc\":\"2.0\",\"id\":1,\"method\":\"tools/list\"}'\n";
  }

  /* ---- log ------------------------------------------------------------ */
  private static function log($fields) {
    $fields['ts'] = gmdate('c');
    $fields['ip'] = isset($_SERVER['REMOTE_ADDR']) ? $_SERVER['REMOTE_ADDR'] : null;
    error_log('snpmaize-mcp ' . json_encode($fields, JSON_UNESCAPED_SLASHES));
  }

  private static function logArgs($args) {
    $out = array();
    foreach ($args as $k => $v) {
      if (is_array($v)) $out[$k] = count($v) . ' items';
      elseif (is_string($v)) $out[$k] = strlen($v) > 80 ? substr($v, 0, 77) . '...' : $v;
      else $out[$k] = $v;
    }
    return $out;
  }
}

final class SnpMcpToolError extends Exception {
  public $kind; public $extra;
  public function __construct($code, $message, $extra = array()) { parent::__construct($message); $this->kind = $code; $this->extra = $extra; }
}

if (!defined('SNPMAIZE_MCP_NO_SERVE')) SnpMcp::serve();
