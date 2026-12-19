#!/usr/bin/env python3
"""Minimal JGI Data Portal client.

Reads the bearer token from the file named by $JGI_TOKEN_FILE so the credential
never appears in a command line, an environment dump, or this repository.

Usage:
  python3 -I jgi.py search  <query> [page_size]
  python3 -I jgi.py org     <organism>
  python3 -I jgi.py get     <url_path> <dest>
"""
import json
import os
import sys
import urllib.error
import urllib.parse
import urllib.request

BASE = "https://files.jgi.doe.gov"


def token():
    p = os.environ.get("JGI_TOKEN_FILE")
    if not p:
        sys.exit("set JGI_TOKEN_FILE to the path holding the bearer token")
    with open(p) as fh:
        return fh.read().strip()


def call(path, params=None, raw=False, dest=None):
    url = BASE + path
    if params:
        url += "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={
        "Authorization": "Bearer " + token(),
        "Accept": "application/json",
        "User-Agent": "jgi-client/1.0",
    })
    try:
        r = urllib.request.urlopen(req, timeout=300)
    except urllib.error.HTTPError as e:
        body = e.read()[:600].decode("utf-8", "replace")
        sys.exit(f"HTTP {e.code} for {path}\n{body}")
    if dest:
        n = 0
        with open(dest, "wb") as fh:
            while True:
                chunk = r.read(1 << 20)
                if not chunk:
                    break
                fh.write(chunk)
                n += len(chunk)
        return n
    data = r.read()
    return data if raw else json.loads(data)


def human(n):
    n = float(n or 0)
    for u in ("B", "KB", "MB", "GB", "TB"):
        if n < 1024:
            return f"{n:.1f}{u}"
        n /= 1024
    return f"{n:.1f}PB"


def walk(node, out, depth=0):
    """Collect file records from the nested organism/file tree."""
    if isinstance(node, dict):
        if "file_name" in node or "file_id" in node:
            out.append(node)
        for k, v in node.items():
            if k != "metadata":
                walk(v, out, depth + 1)
    elif isinstance(node, list):
        for v in node:
            walk(v, out, depth + 1)


def main():
    cmd = sys.argv[1]
    if cmd == "search":
        q = sys.argv[2]
        ps = int(sys.argv[3]) if len(sys.argv) > 3 else 30
        d = call("/search/", {"q": q, "p": 1, "x": ps, "api_version": "2"})
        hits = d.get("organisms", []) or d.get("hits", [])
        print(f"total hits: {d.get('total')}  organisms returned: {len(hits)}")
        for o in hits:
            name = o.get("organism_name") or o.get("name") or "?"
            print(f"\n=== {name}   (id {o.get('id')})")
            files = []
            walk(o.get("files", o), files)
            for f in files[:40]:
                print(f"   {human(f.get('file_size')):>9}  {f.get('file_name')}")
                if f.get("file_path"):
                    print(f"              path: {f.get('file_path')}")
                if f.get("_id") or f.get("file_id"):
                    print(f"              id:   {f.get('_id') or f.get('file_id')}")
    elif cmd == "org":
        d = call("/search/organism/" + sys.argv[2], {"api_version": "2"})
        print(json.dumps(d, indent=1)[:12000])
    elif cmd == "get":
        n = call(sys.argv[2], dest=sys.argv[3])
        print(f"wrote {sys.argv[3]}  {human(n)}")
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
