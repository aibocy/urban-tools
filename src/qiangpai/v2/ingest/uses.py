"""Spatial annotation evidence for building use, independent of project IDs."""
def annotation_use(texts):
    for label in ('住宅','大堂','商业','酒店','公建配套','裙房'):
        fields=[t for t in texts if label in t['text']]
        if fields:
            return dict(use='residential' if label=='住宅' else 'nonresidential',
                        use_label=label,is_residential=label=='住宅',sunlight_protected=label=='住宅',
                        use_source_fields=fields,use_evidence='文字明确：'+label+'（'+ '/'.join(str(t.get('handle','')) for t in fields)+'）')
    return {}
