#!/usr/bin/env python3
"""Generate representative PNG images for the biological analysis report."""

import pickle
import os
import networkx as nx
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg')  # Use non-interactive backend

def visualize_pattern_for_report(pattern, output_path, title):
    """Generate a clean visualization for the report."""
    num_nodes = len(pattern)
    num_edges = pattern.number_of_edges()
    edge_density = num_edges / (num_nodes * (num_nodes - 1)) if num_nodes > 1 else 0

    # Smaller figure for report embedding
    figsize = (8, 6)
    plt.figure(figsize=figsize, facecolor='white')

    # Get node labels
    node_labels = {}
    for n in pattern.nodes():
        node_data = pattern.nodes[n]
        node_id = node_data.get('id', str(n))
        node_label = node_data.get('label', '')
        # Use protein name if available
        if node_id and len(node_id) <= 10:
            node_labels[n] = node_id
        elif node_label:
            node_labels[n] = node_label
        else:
            node_labels[n] = str(n)[:8]

    # Layout
    if num_nodes <= 6:
        pos = nx.circular_layout(pattern, scale=1.5)
    else:
        pos = nx.spring_layout(pattern, k=2.0, seed=42, iterations=100)

    # Colors
    unique_labels = sorted(set(pattern.nodes[n].get('label', 'protein') for n in pattern.nodes()))
    colors = [plt.cm.Set3(unique_labels.index(pattern.nodes[n].get('label', 'protein')) % 12)
              for n in pattern.nodes()]

    # Node size - larger for better label visibility
    node_size = 2800 if num_nodes <= 5 else (2200 if num_nodes <= 7 else 1800)

    # Draw nodes
    nx.draw_networkx_nodes(pattern, pos,
                          node_color=colors,
                          node_size=node_size,
                          edgecolors='#333333',
                          linewidths=2,
                          alpha=0.9)

    # Draw edges
    edge_width = 2.5 if num_nodes <= 5 else 2.0
    nx.draw_networkx_edges(pattern, pos,
                          width=edge_width,
                          edge_color='#666666',
                          alpha=0.7,
                          arrows=pattern.is_directed(),
                          arrowsize=20 if pattern.is_directed() else 0)

    # Draw labels - larger font for better readability
    font_size = 14 if num_nodes <= 5 else (12 if num_nodes <= 7 else 11)
    nx.draw_networkx_labels(pattern, pos,
                           labels=node_labels,
                           font_size=font_size,
                           font_weight='bold',
                           font_color='black')

    # Title with metrics
    plt.title(f"{title}\n({num_nodes} proteins, {num_edges} interactions, density={edge_density:.2f})",
             fontsize=12, fontweight='bold', pad=10)
    plt.axis('off')
    plt.tight_layout()

    # Save
    plt.savefig(output_path, bbox_inches='tight', dpi=150, facecolor='white', edgecolor='none')
    plt.close()
    print(f"Generated: {output_path}")


def main():
    # Load pattern instances
    pkl_path = 'results/patterns_all_instances.pkl'
    if not os.path.exists(pkl_path):
        print(f"Error: {pkl_path} not found")
        return

    print("Loading pattern instances...")
    with open(pkl_path, 'rb') as f:
        output_data = pickle.load(f)

    # Create output directory for report images
    report_img_dir = 'results/report_images'
    os.makedirs(report_img_dir, exist_ok=True)

    # Generate images for each pattern type
    patterns_to_visualize = [
        ('size_3_rank_1', 'Triangle Motif (K3 Clique)'),
        ('size_3_rank_2', 'V-Shape / Linear Chain'),
        ('size_4_rank_1', 'Dense Tetrad Cluster'),
        ('size_5_rank_1', 'Dense Pentad Module'),
        ('size_6_rank_1', 'Extended Network (6 nodes)'),
        ('size_7_rank_1', 'Large Module (7 nodes)'),
        ('size_8_rank_1', 'Complex Network (8 nodes)'),
    ]

    generated = []
    for pattern_key, title in patterns_to_visualize:
        if pattern_key not in output_data:
            print(f"Pattern {pattern_key} not found, skipping")
            continue

        instances = output_data[pattern_key].get('instances', [])
        if not instances:
            print(f"No instances for {pattern_key}, skipping")
            continue

        # Pick first instance as representative
        instance = instances[0]
        output_path = f"{report_img_dir}/{pattern_key}.png"

        try:
            visualize_pattern_for_report(instance, output_path, title)
            generated.append((pattern_key, output_path))
        except Exception as e:
            print(f"Error generating {pattern_key}: {e}")

    print(f"\nGenerated {len(generated)} images in {report_img_dir}/")
    return generated


if __name__ == '__main__':
    main()
