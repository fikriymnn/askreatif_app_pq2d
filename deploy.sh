#!/usr/bin/env bash
# Perbarui server dari GitHub. Dijalankan oleh GitHub Actions lewat SSH:
# hasil build Flutter web (tar.gz) masuk lewat stdin, commit yang dites lewat
# SSH_ORIGINAL_COMMAND. Manual di VPS, tanpa mengganti web: ./deploy.sh < /dev/null
set -euo pipefail

main() {
  cd "$(dirname "$(readlink -f "$0")")"
  local compose="docker compose -f docker-compose.prod.yml"
  local port target old
  port=$(sed -n 's/^API_PORT=//p' .env); port=${port:-8010}

  exec 9> .git/deploy.lock
  flock -w 900 9 || { echo "Deploy lain masih berjalan."; exit 1; }

  echo "==> Terima aplikasi web"
  mkdir -p site
  rm -rf site/new site/new.tgz
  cat > site/new.tgz
  if [ -s site/new.tgz ]; then
    mkdir site/new
    tar -xzf site/new.tgz -C site/new
    [ -f site/new/index.html ] || { echo "Isi arsip web tidak benar."; exit 1; }
    chmod -R a+rX site
  fi
  rm -f site/new.tgz

  echo "==> Cadangan database"
  if [ -n "$($compose ps -q --status running db)" ]; then ./backup.sh; else echo "Database belum berjalan, lewati."; fi

  echo "==> Ambil kode terbaru"
  old=$(git rev-parse HEAD)
  git fetch -q origin main
  target=${SSH_ORIGINAL_COMMAND:-}
  [[ $target =~ ^[0-9a-f]{40}$ ]] || target=origin/main
  git merge -q --ff-only "$target"
  echo "Versi: $(git rev-parse --short "$old") -> $(git rev-parse --short HEAD)"

  echo "==> Bangun dan jalankan ulang"
  $compose build
  if [ -d site/new ]; then
    rm -rf site/old
    if [ -d site/current ]; then mv site/current site/old; fi
    mv site/new site/current
  fi
  $compose up -d

  echo "==> Tunggu API sehat"
  for _ in $(seq 1 45); do
    if curl -fsS "http://127.0.0.1:$port/health" > /dev/null 2>&1; then
      echo "OK: API sehat (versi $(git rev-parse --short HEAD))"
      exit 0
    fi
    sleep 2
  done

  echo "GAGAL: API tidak sehat. Log terakhir:"
  $compose logs api --tail 40
  echo "Kembali ke kode sebelumnya: git reset --hard $old && $compose up -d --build"
  exit 1
}

main
