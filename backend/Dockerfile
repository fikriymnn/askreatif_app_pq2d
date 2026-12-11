FROM python:3.12-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1

RUN useradd --create-home appuser
WORKDIR /app

COPY requirements.txt .
RUN pip install -r requirements.txt

# Own the code as appuser and make it readable regardless of host file modes
# (files checked out with 0600 on macOS would otherwise be unreadable).
COPY --chown=appuser:appuser --chmod=755 app ./app
COPY --chown=appuser:appuser --chmod=755 alembic.ini ./
COPY --chown=appuser:appuser --chmod=755 migrations ./migrations

USER appuser
EXPOSE 8000
CMD ["uvicorn", "app.main:app", "--host", "0.0.0.0", "--port", "8000"]
