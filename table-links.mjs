// MySTRA 0.1 resolves CSV values, but its theme opens an empty table dialog.
// In a link or table cell, keep the resolved text and let MyST handle navigation.
function flattenValues(node, inside = false) {
  if (!node.children) return;
  const target = inside || ['link', 'crossReference', 'tableCell'].includes(node.type);
  node.children = node.children.flatMap(child => {
    const ref = child.data?.astra;
    if (target && ref?.kind === 'value' && ref.type === 'table') return child.children;
    flattenValues(child, target);
    return [child];
  });
}

export default {
  name: 'table-links',
  transforms: [{
    name: 'table-links',
    stage: 'document',
    plugin: () => tree => flattenValues(tree),
  }],
};
