# Stimm-Protokoll

Android-App zur Selbstmessung der Stimme: Ein gehaltenes „Aaa“ wird aufgenommen, daraus werden
**CPPS** (Cepstral Peak Prominence Smoothed) und **HNR** (Harmonics-to-Noise Ratio) berechnet und
als Verlauf angezeigt. Zu frei wählbaren Zeiten erinnert die App per Benachrichtigung.

- Die App-Oberfläche liegt in `app/src/main/assets/index.html` (HTML/JavaScript, Analyse läuft auf dem Gerät).
- Die Android-Hülle (`MainActivity.java`) gibt ihr Mikrofon, Dateiauswahl und Erinnerungen.
- Bei jedem Push auf `main` baut GitHub Actions die Datei `Stimm-Protokoll.apk` und legt sie unter **Releases** ab.

Alle Messwerte bleiben auf dem Handy. Die Werte sind nur mit eigenen Messungen vergleichbar und ersetzen keine
Messung in der Logopädie.

Hinweis: `app/stimm.keystore` ist ein fester Signierschlüssel, damit neue Versionen als Update installiert werden.
Für eine Veröffentlichung im Play Store braucht es einen eigenen, geheim gehaltenen Schlüssel.
