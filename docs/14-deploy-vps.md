# 14. Deploy ke VPS

[← Daftar modul](README.md)

Aplikasi web dan API berjalan di satu alamat: `https://pos.askreatif.com`. Polanya sama dengan RMS: Docker Compose di belakang Nginx aaPanel, dan push ke `main` langsung men-deploy.

```mermaid
flowchart LR
  P[Push ke main] --> T[GitHub Actions<br/>tes + build web]
  T -->|SSH| D[deploy.sh di VPS]
  D --> A[api: 127.0.0.1:8010<br/>API + web]
  N[Nginx aaPanel<br/>HTTPS] --> A
  A --> B[(PostgreSQL)]
```

| Berkas | Fungsi |
|---|---|
| [docker-compose.prod.yml](../docker-compose.prod.yml) | Database dan API untuk server. Database tidak membuka port |
| [deploy.sh](../deploy.sh) | Cadangan, ambil kode, bangun ulang, cek kesehatan |
| [backup.sh](../backup.sh) | Cadangan database ke `backups/`, 14 terakhir |
| [.github/workflows/deploy.yml](../.github/workflows/deploy.yml) | Tes, build Flutter web, lalu deploy |
| [.env.example](../.env.example) | Isian rahasia di server |
| [site.py](../backend/app/site.py) | Login situs dan penyajian aplikasi web |

**Di VPS jangan memakai `backend/docker-compose.yml`.** Berkas itu untuk laptop: port 8000 bentrok dengan RMS dan port database terbuka ke internet.

## Menyiapkan pertama kali

1. **DNS:** tambahkan A record `pos` di DNS `askreatif.com` ke IP VPS. Jangan ubah record `@` dan `www`: itu situs utama di Vercel.
2. **Kunci SSH** di laptop: `ssh-keygen -t ed25519 -N "" -C askreatif-deploy -f ~/.ssh/askreatif_deploy`.
3. **Secret GitHub** (Settings → Secrets and variables → Actions): `VPS_HOST` berisi IP VPS, `VPS_SSH_KEY` berisi kunci privat.
4. **Di VPS**, sebagai root:

   ```bash
   git clone https://github.com/fikriymnn/askreatif_app_pq2d.git /opt/askreatif
   cd /opt/askreatif
   git remote set-url --push origin DISABLED
   (umask 077; printf 'POSTGRES_PASSWORD=%s\nSITE_PASSWORD=%s\nAPI_PORT=8010\n' "$(openssl rand -hex 24)" "$(openssl rand -hex 12)" > .env)
   ```

   Jika repo dibuat privat, pasang deploy key (read-only) dan clone lewat SSH, seperti RMS.

5. **Izinkan kunci deploy**, satu baris di `/root/.ssh/authorized_keys`. Kunci ini hanya bisa menjalankan `deploy.sh`:

   ```text
   command="/opt/askreatif/deploy.sh",restrict ssh-ed25519 AAAA... askreatif-deploy
   ```

6. **aaPanel:** tambah situs, pasang SSL Let's Encrypt dan Force HTTPS, **baru** pasang reverse proxy ke `http://127.0.0.1:8010` tanpa cache.
7. **Deploy pertama:** GitHub → Actions → Deploy ke VPS → Run workflow.
8. **Cadangan harian:** aaPanel → Cron → Shell Script, `/opt/askreatif/backup.sh`.

`POSTGRES_PASSWORD` hanya berlaku saat database pertama kali dibuat. Jangan menggantinya di `.env` setelah itu.

## Login

Login aktif hanya jika `SITE_PASSWORD` di `.env` VPS terisi. Kalau kosong, siapa pun yang tahu alamatnya bisa membaca dan mengubah data, jadi pakai data contoh saja. **Isi lagi sebelum memasukkan data pelanggan asli.**

Nama pengguna `askreatif`, kata sandinya `SITE_PASSWORD` di `.env` VPS. Setelah mengganti `SITE_PASSWORD`, jalankan `docker compose -f docker-compose.prod.yml up -d`.

- Ini satu kata sandi bersama. Server tidak membedakan konsultan, dan tidak membatasi percobaan login.
- Aplikasi Android, iOS, dan desktop belum bisa mengirim login ini. Selama login aktif, buka lewat browser di HP.

## Perintah sehari-hari

Dari `/opt/askreatif`:

| Keperluan | Perintah |
|---|---|
| Status | `docker compose -f docker-compose.prod.yml ps` |
| Log API | `docker compose -f docker-compose.prod.yml logs api --tail 100` |
| Deploy ulang tanpa mengganti web | `./deploy.sh < /dev/null` |
| Cadangan sekarang | `./backup.sh` |
| Lihat isi cadangan di database terpisah | `createdb` lalu `pg_restore` ke database `cek`, jangan langsung ke `askreatif` |

Aplikasi web versi sebelumnya ada di `site/old`.

**Jangan** menjalankan `docker compose down -v` (menghapus database), mengubah kode langsung di VPS, atau menyentuh folder RMS dan LKI.
