<?php
// PocketScape usage counter for molspur.de.
// POST: adds 1 to today's count (one search). GET: returns {"total": N}.
// Stores only dates and counts: no IP address, no search term, no cookie.
declare(strict_types=1);

header('Content-Type: application/json; charset=utf-8');
header('Cache-Control: no-store');
header('X-Content-Type-Options: nosniff');

$dir  = __DIR__ . '/data';
$file = $dir . '/usage.json';

function read_counts(string $file): array {
    $raw = @file_get_contents($file);
    $d = $raw ? json_decode($raw, true) : null;
    if (!is_array($d) || !isset($d['total'], $d['days']) || !is_array($d['days'])) {
        $d = ['total' => 0, 'days' => []];
    }
    return $d;
}

$method = $_SERVER['REQUEST_METHOD'] ?? 'GET';

if ($method === 'GET') {
    $d = read_counts($file);
    echo json_encode(['total' => (int) $d['total']]);
    exit;
}

if ($method !== 'POST') {
    http_response_code(405);
    echo '{}';
    exit;
}

// Count only requests sent by the tool itself from molspur.de.
$origin = $_SERVER['HTTP_ORIGIN'] ?? '';
$allowed = ['https://molspur.de', 'https://www.molspur.de'];
if (!in_array($origin, $allowed, true) || ($_SERVER['HTTP_X_POCKETSCAPE'] ?? '') !== 'search') {
    http_response_code(403);
    echo '{}';
    exit;
}

if (!is_dir($dir)) { @mkdir($dir, 0755, true); }
$fp = @fopen($file, 'c+');
if (!$fp) { http_response_code(500); echo '{}'; exit; }
flock($fp, LOCK_EX);
$raw = stream_get_contents($fp);
$d = $raw ? json_decode($raw, true) : null;
if (!is_array($d) || !isset($d['total'], $d['days']) || !is_array($d['days'])) {
    $d = ['total' => 0, 'days' => []];
}
$day = (new DateTime('now', new DateTimeZone('Europe/Berlin')))->format('Y-m-d');
$d['days'][$day] = (int) ($d['days'][$day] ?? 0) + 1;
$d['total'] = (int) $d['total'] + 1;
ksort($d['days']);
ftruncate($fp, 0);
rewind($fp);
fwrite($fp, json_encode($d, JSON_PRETTY_PRINT));
fflush($fp);
flock($fp, LOCK_UN);
fclose($fp);

echo json_encode(['total' => $d['total']]);
