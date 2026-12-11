import 'package:askreatif_app/color_theme.dart';
import 'package:material_ui/material_ui.dart';

import '../consultant_scope.dart';
import '../widgets/common.dart';
import 'consultant_shell.dart';

class SettingsPage extends StatefulWidget {
  const SettingsPage({super.key});

  @override
  State<SettingsPage> createState() => _SettingsPageState();
}

class _SettingsPageState extends State<SettingsPage> {
  final _url = TextEditingController();
  final _name = TextEditingController();
  String? _syncedUrl;
  bool _testing = false;
  String? _testResult;
  bool _testOk = false;

  @override
  void didChangeDependencies() {
    super.didChangeDependencies();
    final c = ConsultantScope.of(context);
    // Follow the stored settings once they load, without overwriting typing.
    final stored = '${c.baseUrl}|${c.consultantName}';
    if (_syncedUrl != stored) {
      _url.text = c.baseUrl;
      _name.text = c.consultantName;
      _syncedUrl = stored;
    }
  }

  @override
  void dispose() {
    _url.dispose();
    _name.dispose();
    super.dispose();
  }

  Future<void> _test() async {
    setState(() {
      _testing = true;
      _testResult = null;
    });
    final (ok, message) = await ConsultantScope.read(context).testConnection(_url.text);
    if (!mounted) return;
    setState(() {
      _testing = false;
      _testOk = ok;
      _testResult = message;
    });
  }

  Future<void> _save() async {
    final c = ConsultantScope.read(context);
    await c.saveSettings(baseUrl: _url.text, consultantName: _name.text);
    if (!mounted) return;
    _url.text = c.baseUrl;
    showInfo(context, c.error == null ? 'Pengaturan disimpan' : 'Disimpan, tapi server belum bisa dihubungi');
  }

  @override
  Widget build(BuildContext context) {
    return Scaffold(
      appBar: const TabHeader(title: 'Pengaturan'),
      body: PageFrame(
        maxWidth: 640,
        child: ListView(
          padding: const EdgeInsets.symmetric(vertical: 8),
          children: [
            SectionCard(
              title: 'Server API',
              subtitle: 'Alamat backend FastAPI (docker compose)',
              child: Column(
                crossAxisAlignment: CrossAxisAlignment.stretch,
                children: [
                  TextField(
                    controller: _url,
                    keyboardType: TextInputType.url,
                    autocorrect: false,
                    decoration: const InputDecoration(
                      labelText: 'Alamat server',
                      hintText: 'http://192.168.1.10:8000',
                      border: OutlineInputBorder(),
                    ),
                  ),
                  const SizedBox(height: 8),
                  const Text(
                    'Di laptop yang sama: http://localhost:8000. Emulator Android: '
                    'http://10.0.2.2:8000. HP/tablet di Wi-Fi yang sama: alamat IP laptop, '
                    'misalnya http://192.168.1.10:8000.',
                    style: TextStyle(fontSize: 12, color: AppTheme.textSecondary, height: 1.4),
                  ),
                  const SizedBox(height: 12),
                  Row(
                    children: [
                      OutlinedButton.icon(
                        onPressed: _testing ? null : _test,
                        icon: _testing
                            ? const SizedBox.square(dimension: 16, child: CircularProgressIndicator(strokeWidth: 2))
                            : const Icon(Icons.wifi_tethering),
                        label: const Text('Tes koneksi'),
                      ),
                    ],
                  ),
                  if (_testResult != null) ...[
                    const SizedBox(height: 12),
                    NoticeBox(
                      text: _testResult!,
                      icon: _testOk ? Icons.check_circle_outline : Icons.error_outline,
                      color: _testOk ? AppTheme.green400 : const Color(0xFFE57373),
                    ),
                  ],
                ],
              ),
            ),
            const SizedBox(height: 12),
            SectionCard(
              title: 'Konsultan',
              subtitle: 'Nama ini tercatat di setiap sesi konsultasi',
              child: TextField(
                controller: _name,
                textCapitalization: TextCapitalization.words,
                decoration: const InputDecoration(
                  labelText: 'Nama konsultan',
                  border: OutlineInputBorder(),
                ),
              ),
            ),
            const SizedBox(height: 16),
            FilledButton.icon(
              onPressed: _save,
              icon: const Icon(Icons.save_outlined),
              label: const Text('Simpan'),
            ),
            const SizedBox(height: 24),
          ],
        ),
      ),
    );
  }
}
