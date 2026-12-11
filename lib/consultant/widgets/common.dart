import 'package:askreatif_app/color_theme.dart';
import 'package:material_ui/material_ui.dart';

import '../api/models.dart';
import '../theme.dart';

/// Centres content and caps its width so lines stay readable on tablets
/// and desktops; padding shrinks on phones.
class PageFrame extends StatelessWidget {
  const PageFrame({super.key, required this.child, this.maxWidth = 1100});

  final Widget child;
  final double maxWidth;

  @override
  Widget build(BuildContext context) {
    final compact = windowSizeOf(context) == WindowSize.compact;
    return Align(
      alignment: Alignment.topCenter,
      child: ConstrainedBox(
        constraints: BoxConstraints(maxWidth: maxWidth),
        child: Padding(
          padding: EdgeInsets.symmetric(horizontal: compact ? 12 : 24),
          child: child,
        ),
      ),
    );
  }
}

class SectionCard extends StatelessWidget {
  const SectionCard({
    super.key,
    this.title,
    this.subtitle,
    this.trailing,
    required this.child,
    this.padding = const EdgeInsets.all(16),
  });

  final String? title;
  final String? subtitle;
  final Widget? trailing;
  final Widget child;
  final EdgeInsets padding;

  @override
  Widget build(BuildContext context) {
    final t = Theme.of(context).textTheme;
    // Material (not a coloured Container) so ListTile/InkWell ink inside
    // the card is painted on this surface and stays visible.
    return Material(
      color: AppTheme.bgCard,
      shape: RoundedRectangleBorder(
        borderRadius: BorderRadius.circular(12),
        side: const BorderSide(color: AppTheme.border),
      ),
      clipBehavior: Clip.antiAlias,
      child: Padding(
        padding: padding,
        child: Column(
        crossAxisAlignment: CrossAxisAlignment.stretch,
        mainAxisSize: MainAxisSize.min,
        children: [
          if (title != null) ...[
            Row(
              crossAxisAlignment: CrossAxisAlignment.start,
              children: [
                Expanded(
                  child: Column(
                    crossAxisAlignment: CrossAxisAlignment.start,
                    children: [
                      Text(title!, style: t.titleMedium?.copyWith(fontWeight: FontWeight.w600)),
                      if (subtitle != null) ...[
                        const SizedBox(height: 2),
                        Text(subtitle!, style: t.bodySmall?.copyWith(color: AppTheme.textSecondary)),
                      ],
                    ],
                  ),
                ),
                ?trailing,
              ],
            ),
            const SizedBox(height: 12),
          ],
          child,
        ],
        ),
      ),
    );
  }
}

class FamilyBadge extends StatelessWidget {
  const FamilyBadge({super.key, required this.code, this.name});

  final String? code;
  final String? name;

  @override
  Widget build(BuildContext context) {
    final c = familyColor(code);
    final letter = code ?? '?';
    return Tooltip(
      message: name == null ? 'Famili $letter' : 'Famili $letter · $name',
      child: Container(
        padding: EdgeInsets.symmetric(horizontal: name == null ? 0 : 8),
        constraints: const BoxConstraints(minWidth: 26, minHeight: 26),
        alignment: Alignment.center,
        decoration: BoxDecoration(
          color: c.withValues(alpha: 0.16),
          borderRadius: BorderRadius.circular(13),
          border: Border.all(color: c.withValues(alpha: 0.55)),
        ),
        child: Text(
          name == null ? letter : '$letter · $name',
          style: TextStyle(color: c, fontWeight: FontWeight.w700, fontSize: 12),
        ),
      ),
    );
  }
}

class RoleChip extends StatelessWidget {
  const RoleChip({super.key, required this.role, this.auto = false});

  final NoteRole role;

  /// True when the role comes from Psat rather than the consultant.
  final bool auto;

  @override
  Widget build(BuildContext context) {
    final c = roleColor(role.api);
    return Container(
      padding: const EdgeInsets.symmetric(horizontal: 8, vertical: 3),
      decoration: BoxDecoration(
        color: c.withValues(alpha: 0.14),
        borderRadius: BorderRadius.circular(6),
      ),
      child: Text(
        auto ? '${role.label} · auto' : role.label,
        style: TextStyle(color: c, fontSize: 12, fontWeight: FontWeight.w600),
      ),
    );
  }
}

class StatusChip extends StatelessWidget {
  const StatusChip({super.key, required this.status});

  final OrderStatus status;

  @override
  Widget build(BuildContext context) {
    final (Color c, IconData icon) = switch (status) {
      OrderStatus.pending => (const Color(0xFFFFB74D), Icons.schedule),
      OrderStatus.paid => (const Color(0xFF64B5F6), Icons.payments_outlined),
      OrderStatus.macerating => (const Color(0xFFBA68C8), Icons.hourglass_bottom),
      OrderStatus.ready => (AppTheme.green400, Icons.check_circle_outline),
      OrderStatus.delivered => (AppTheme.textSecondary, Icons.inventory_2_outlined),
      OrderStatus.cancelled => (const Color(0xFFE57373), Icons.block),
    };
    return Container(
      padding: const EdgeInsets.symmetric(horizontal: 10, vertical: 4),
      decoration: BoxDecoration(
        color: c.withValues(alpha: 0.14),
        borderRadius: BorderRadius.circular(20),
      ),
      child: Row(
        mainAxisSize: MainAxisSize.min,
        children: [
          Icon(icon, size: 14, color: c),
          const SizedBox(width: 6),
          Text(status.label, style: TextStyle(color: c, fontSize: 12, fontWeight: FontWeight.w600)),
        ],
      ),
    );
  }
}

/// 1–5 stars; tapping the current value clears it.
class StarRating extends StatelessWidget {
  const StarRating({super.key, required this.value, required this.onChanged, this.size = 26});

  final int? value;
  final ValueChanged<int?> onChanged;
  final double size;

  @override
  Widget build(BuildContext context) {
    return Row(
      mainAxisSize: MainAxisSize.min,
      children: [
        for (var i = 1; i <= 5; i++)
          Semantics(
            button: true,
            label: '$i bintang',
            selected: value == i,
            child: InkResponse(
              radius: size * 0.8,
              onTap: () => onChanged(value == i ? null : i),
              child: Padding(
                padding: const EdgeInsets.all(2),
                child: Icon(
                  (value ?? 0) >= i ? Icons.star_rounded : Icons.star_outline_rounded,
                  size: size,
                  color: (value ?? 0) >= i ? const Color(0xFFFFCA28) : AppTheme.textMuted,
                ),
              ),
            ),
          ),
      ],
    );
  }
}

class MessagePanel extends StatelessWidget {
  const MessagePanel({
    super.key,
    required this.icon,
    required this.title,
    this.message,
    this.action,
    this.tone,
  });

  final IconData icon;
  final String title;
  final String? message;
  final Widget? action;
  final Color? tone;

  @override
  Widget build(BuildContext context) {
    final t = Theme.of(context).textTheme;
    final c = tone ?? AppTheme.textSecondary;
    return Center(
      child: Padding(
        padding: const EdgeInsets.all(32),
        child: ConstrainedBox(
          constraints: const BoxConstraints(maxWidth: 420),
          child: Column(
            mainAxisSize: MainAxisSize.min,
            children: [
              Icon(icon, size: 44, color: c),
              const SizedBox(height: 12),
              Text(title, textAlign: TextAlign.center, style: t.titleMedium),
              if (message != null) ...[
                const SizedBox(height: 6),
                Text(
                  message!,
                  textAlign: TextAlign.center,
                  style: t.bodyMedium?.copyWith(color: AppTheme.textSecondary),
                ),
              ],
              if (action != null) ...[const SizedBox(height: 16), action!],
            ],
          ),
        ),
      ),
    );
  }
}

class ErrorPanel extends StatelessWidget {
  const ErrorPanel({super.key, required this.message, this.onRetry});

  final String message;
  final VoidCallback? onRetry;

  @override
  Widget build(BuildContext context) => MessagePanel(
        icon: Icons.cloud_off_outlined,
        title: 'Gagal memuat data',
        message: message,
        tone: const Color(0xFFE57373),
        action: onRetry == null
            ? null
            : OutlinedButton.icon(
                onPressed: onRetry,
                icon: const Icon(Icons.refresh),
                label: const Text('Coba lagi'),
              ),
      );
}

/// Amber note box used for solver warnings and hints.
class NoticeBox extends StatelessWidget {
  const NoticeBox({super.key, required this.text, this.icon = Icons.info_outline, this.color = const Color(0xFFFFCA28)});

  final String text;
  final IconData icon;
  final Color color;

  @override
  Widget build(BuildContext context) {
    return Container(
      padding: const EdgeInsets.all(12),
      decoration: BoxDecoration(
        color: color.withValues(alpha: 0.08),
        borderRadius: BorderRadius.circular(10),
        border: Border.all(color: color.withValues(alpha: 0.35)),
      ),
      child: Row(
        crossAxisAlignment: CrossAxisAlignment.start,
        children: [
          Icon(icon, size: 18, color: color),
          const SizedBox(width: 10),
          Expanded(child: Text(text, style: const TextStyle(height: 1.35))),
        ],
      ),
    );
  }
}

void showError(BuildContext context, Object error) {
  ScaffoldMessenger.of(context)
    ..hideCurrentSnackBar()
    ..showSnackBar(SnackBar(content: Text('$error'), behavior: SnackBarBehavior.floating));
}

void showInfo(BuildContext context, String message, {SnackBarAction? action}) {
  ScaffoldMessenger.of(context)
    ..hideCurrentSnackBar()
    ..showSnackBar(SnackBar(content: Text(message), action: action, behavior: SnackBarBehavior.floating));
}
