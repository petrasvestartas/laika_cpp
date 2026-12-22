# run.py <driver> <cases.tsv> <run dir> [--subset subset.tsv] [--jobs 2] [--timeout 60]
# Persistent batch workers (--jobs <= 2) with per-boolean watchdog timeout (respawning a worker on timeout or crash),
# appended to <run dir>/results.tsv as each boolean finishes (a rerun resumes):
#   suite case op status wall bool_s faces edges vertices valid solid volume message [closure]
# The first boolean of each case also measures our operands: <run dir>/operands.tsv  suite case volA validA volB validB [closureA closureB]
# Each result's geometry goes to <run dir>/geo/<suite>__<case>__<op>.json for geo.py: the timeout is on the boolean
# (its BOOL line), the measuring and viewer's mesh after it have GEO_LIMIT seconds of their own.
import collections, os, random, re, resource, subprocess, sys, threading, time
drv, cases_f, out = sys.argv[1:4]
opt = dict(zip(sys.argv[4::2], sys.argv[5::2]))
jobs, limit = int(opt.get('--jobs', 2)), float(opt.get('--timeout', 60))
OPS = ['intersection', 'union', 'a-b', 'b-a', 'xor']
GEO_LIMIT = 60.0
os.makedirs(out + '/geo', exist_ok=True)
cases = {}
for l in open(cases_f):
    if not l.startswith('#') and l.strip():
        w = l.rstrip('\n').split('\t')
        cases[(w[0], w[1])] = w
if '--subset' in opt:
    todo = [tuple(l.rstrip('\n').split('\t')[:3]) for l in open(opt['--subset']) if not l.startswith('#') and l.strip()]
else:
    todo = [(s, c, op) for (s, c) in cases for op in OPS]
    random.Random(7).shuffle(todo)
res, ops_f = out + '/results.tsv', out + '/operands.tsv'
done = {tuple(l.split('\t')[:3]) for l in open(res)} if os.path.exists(res) else set()
measured = {tuple(l.split('\t')[:2]) for l in open(ops_f)} if os.path.exists(ops_f) else set()
todo = [k for k in todo if k not in done and k[:2] in cases]
first = {}
for k in todo:
    first.setdefault(k[:2], k)

# Group tasks by operand A base spec so each persistent worker parses each STEP file once across its cases/ops
by_part = collections.OrderedDict()
for k in todo:
    w = cases[k[:2]]
    part = w[4].split('|')[0]
    by_part.setdefault(part, []).append(k)
part_queue = collections.deque(by_part.values())


def cap():
    resource.setrlimit(resource.RLIMIT_AS, (6 << 30, 6 << 30))
    os.nice(5)


def spawn():
    return subprocess.Popen([drv, 'batch'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            text=True, bufsize=1, preexec_fn=cap)


def readline_timeout(proc, secs):
    box = [None]
    def reader():
        try:
            box[0] = proc.stdout.readline()
        except Exception:
            box[0] = ''
    th = threading.Thread(target=reader, daemon=True)
    th.start()
    th.join(secs)
    return None if th.is_alive() else box[0]


q_lock = threading.Lock()
w_lock = threading.Lock()
fr = open(res, 'a')
fo = open(ops_f, 'a')


def worker():
    proc = spawn()
    try:
        while True:
            with q_lock:
                if not part_queue:
                    break
                batch = part_queue.popleft()
            for key in batch:
                suite, case, op = key
                w = cases[(suite, case)]
                do_ops = '1' if (first[(suite, case)] == key and (suite, case) not in measured) else '0'
                geo = '%s/geo/%s__%s__%s.json' % (out, suite, re.sub(r'[^A-Za-z0-9_.-]', '_', case), op)
                cmd = '\t'.join([w[4], w[5], op, w[3], do_ops, geo]) + '\n'
                t0 = time.time()
                try:
                    proc.stdin.write(cmd)
                    proc.stdin.flush()
                except Exception:
                    try:
                        proc.kill(); proc.wait()
                    except Exception:
                        pass
                    proc = spawn()
                    proc.stdin.write(cmd)
                    proc.stdin.flush()

                lines = []
                got_bool = False
                timed_out_bool = False
                timed_out_geo = False
                crashed = False
                deadline = t0 + limit
                while True:
                    rem = max(0.05, deadline - time.time())
                    if time.time() >= deadline:
                        l = None
                    else:
                        l = readline_timeout(proc, rem)
                    if l is None:
                        if not got_bool:
                            timed_out_bool = True
                        else:
                            timed_out_geo = True
                        break
                    if l == '':
                        crashed = True
                        break
                    s = l.rstrip('\n')
                    if s == 'BATCH_DONE':
                        break
                    lines.append(s)
                    if s.startswith('BOOL ') and not got_bool:
                        got_bool = True
                        deadline = time.time() + GEO_LIMIT

                wall = time.time() - t0
                o = next((l.split()[1:] for l in lines if l.startswith('OPS ')), None)
                if timed_out_bool:
                    try:
                        proc.kill(); proc.wait()
                    except Exception:
                        pass
                    proc = spawn()
                    if os.path.exists(geo):
                        os.remove(geo)
                    rec = ['TIMEOUT', '%g' % limit, '0', '0', '0', '0', '0', 'nan', 'timeout %gs' % limit]
                else:
                    rc = None
                    if timed_out_geo or crashed:
                        try:
                            if timed_out_geo:
                                proc.kill()
                            proc.wait(timeout=2)
                        except Exception:
                            pass
                        rc = proc.returncode
                        proc = spawn()
                    so_set = set(lines)
                    if 'GEO ok' not in so_set and os.path.exists(geo):
                        os.remove(geo)
                    if got_bool and not any(l.startswith('MESH ok') for l in lines):
                        why_m = ('face_meshes() not back in %d s' % int(GEO_LIMIT)) if timed_out_geo else ('the process ended in face_meshes(): status %s' % rc)
                        open(geo + '.mesh', 'w').write('{"failed": "%s"}' % why_m)
                    b = next((l.split(None, 10) for l in lines if l.startswith('BOOL ')), None)
                    if b:
                        rec = [b[2], b[3]] + b[4:10] + [' '.join(b[10:])] + [l.split()[1] for l in lines if l.startswith('CLOSURE ')][:1]
                    else:
                        why = ('signal %d' % -rc) if (rc is not None and rc < 0) else ('exit %s' % rc)
                        rec = ['CRASH', '0', '0', '0', '0', '0', '0', 'nan', why]

                with w_lock:
                    fr.write('\t'.join(list(key) + [rec[0], '%.3f' % wall] + rec[1:]) + '\n')
                    fr.flush()
                    if o:
                        measured.add(key[:2])
                        fo.write('\t'.join(list(key[:2]) + o) + '\n')
                        fo.flush()
    finally:
        try:
            proc.stdin.close()
            proc.wait(timeout=3)
        except Exception:
            try:
                proc.kill()
            except Exception:
                pass


if todo:
    threads = [threading.Thread(target=worker) for _ in range(min(jobs, len(part_queue)))]
    for th in threads:
        th.start()
    for th in threads:
        th.join()
fr.close()
fo.close()
