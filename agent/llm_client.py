#!/usr/bin/env python3
"""
Hybrid Free-Tier LLM Client for MicroBioPilot-16S (Zero Third-Party SDKs).

Backend Priority:
  1. Google Gemini API free tier (GEMINI_API_KEY in .env or env vars -> gemini-2.5-flash)
  2. OpenAI-compatible / Local Ollama (OPENAI_API_KEY or OLLAMA_MODEL)
  3. Automatic Deterministic Offline Fallback (never crashes during offline demos)

Privacy Guarantee:
  Only receives compact (<1 KB) aggregate JSON profiles/observations and user queries.
"""
from __future__ import annotations

import json
import os
import urllib.error
import urllib.request
from dataclasses import dataclass
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]


def load_dotenv(repo_root: Path = REPO_ROOT) -> None:
    """Lightweight .env loader without requiring python-dotenv."""
    env_path = Path(repo_root) / ".env"
    if not env_path.exists():
        return
    for raw in env_path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, val = line.split("=", 1)
        key = key.strip()
        val = val.strip().strip('"').strip("'")
        if key and key not in os.environ and val:
            os.environ[key] = val


@dataclass
class LLMResponse:
    text: str
    backend: str  # "gemini" | "openai_compatible" | "deterministic_fallback"
    model: str
    prompt_tokens: int = 0
    completion_tokens: int = 0
    error: str | None = None


class HybridLLMClient:
    """Zero-dependency hybrid LLM adapter with automatic deterministic fallback."""

    def __init__(self, repo_root: Path = REPO_ROOT) -> None:
        load_dotenv(repo_root)
        self.gemini_key = os.environ.get("GEMINI_API_KEY", "").strip()
        self.gemini_model = os.environ.get("GEMINI_MODEL", "gemini-2.5-flash").strip()
        self.openai_key = os.environ.get("OPENAI_API_KEY", "").strip()
        self.openai_base = os.environ.get("OPENAI_BASE_URL", "https://api.openai.com/v1").rstrip("/")
        self.openai_model = os.environ.get("OPENAI_MODEL", "gpt-4o-mini").strip()
        self.ollama_model = os.environ.get("OLLAMA_MODEL", "").strip()
        self.ollama_base = os.environ.get("OLLAMA_BASE_URL", "http://localhost:11434/v1").rstrip("/")
        self.total_prompt_tokens = 0
        self.total_completion_tokens = 0
        self.raw_bytes_avoided = 0

    @property
    def active_backend(self) -> str:
        if self.gemini_key:
            return f"gemini ({self.gemini_model})"
        if self.openai_key:
            return f"openai ({self.openai_model})"
        if self.ollama_model:
            return f"ollama ({self.ollama_model})"
        return "deterministic_fallback (offline / zero-cost)"

    def record_compression(self, raw_bytes: int, compressed_text: str) -> None:
        self.raw_bytes_avoided += max(0, raw_bytes - len(compressed_text.encode("utf-8")))

    def _call_gemini(self, system_prompt: str, user_prompt: str, json_mode: bool = False, timeout: int = 30) -> LLMResponse:
        url = f"https://generativelanguage.googleapis.com/v1beta/models/{self.gemini_model}:generateContent?key={self.gemini_key}"
        payload: dict = {
            "system_instruction": {"parts": [{"text": system_prompt}]},
            "contents": [{"role": "user", "parts": [{"text": user_prompt}]}],
            "generationConfig": {"temperature": 0.15},
        }
        if json_mode:
            payload["generationConfig"]["responseMimeType"] = "application/json"
        req = urllib.request.Request(
            url,
            data=json.dumps(payload).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            body = json.loads(resp.read().decode("utf-8"))
        text = body["candidates"][0]["content"]["parts"][0]["text"]
        usage = body.get("usageMetadata", {})
        pt = int(usage.get("promptTokenCount", len(user_prompt) // 4))
        ct = int(usage.get("candidatesTokenCount", len(text) // 4))
        self.total_prompt_tokens += pt
        self.total_completion_tokens += ct
        return LLMResponse(text=text, backend="gemini", model=self.gemini_model, prompt_tokens=pt, completion_tokens=ct)

    def _call_openai_compat(
        self,
        base_url: str,
        api_key: str,
        model: str,
        system_prompt: str,
        user_prompt: str,
        json_mode: bool = False,
        timeout: int = 30,
    ) -> LLMResponse:
        url = f"{base_url}/chat/completions"
        payload: dict = {
            "model": model,
            "temperature": 0.15,
            "messages": [
                {"role": "system", "content": system_prompt},
                {"role": "user", "content": user_prompt},
            ],
        }
        if json_mode:
            payload["response_format"] = {"type": "json_object"}
        headers = {"Content-Type": "application/json"}
        if api_key:
            headers["Authorization"] = f"Bearer {api_key}"
        req = urllib.request.Request(url, data=json.dumps(payload).encode("utf-8"), headers=headers, method="POST")
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            body = json.loads(resp.read().decode("utf-8"))
        text = body["choices"][0]["message"]["content"]
        usage = body.get("usage", {})
        pt = int(usage.get("prompt_tokens", len(user_prompt) // 4))
        ct = int(usage.get("completion_tokens", len(text) // 4))
        self.total_prompt_tokens += pt
        self.total_completion_tokens += ct
        return LLMResponse(text=text, backend="openai_compatible", model=model, prompt_tokens=pt, completion_tokens=ct)

    def generate(
        self,
        system_prompt: str,
        user_prompt: str,
        fallback_text: str,
        json_mode: bool = False,
        timeout: int = 25,
    ) -> LLMResponse:
        """Call active LLM backend; gracefully return fallback_text on offline/error."""
        last_err = None
        if self.gemini_key:
            try:
                return self._call_gemini(system_prompt, user_prompt, json_mode=json_mode, timeout=timeout)
            except Exception as exc:
                last_err = f"Gemini fallback ({type(exc).__name__}: {exc})"
        if self.openai_key:
            try:
                return self._call_openai_compat(
                    self.openai_base, self.openai_key, self.openai_model,
                    system_prompt, user_prompt, json_mode=json_mode, timeout=timeout,
                )
            except Exception as exc:
                last_err = f"OpenAI fallback ({type(exc).__name__}: {exc})"
        if self.ollama_model:
            try:
                return self._call_openai_compat(
                    self.ollama_base, "", self.ollama_model,
                    system_prompt, user_prompt, json_mode=json_mode, timeout=timeout,
                )
            except Exception as exc:
                last_err = f"Ollama fallback ({type(exc).__name__}: {exc})"
        return LLMResponse(
            text=fallback_text,
            backend="deterministic_fallback",
            model="local-16s-rules",
            prompt_tokens=0,
            completion_tokens=0,
            error=last_err,
        )
